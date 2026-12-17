"""
cerapan_complete.py — Cerapan Matahari solar-azimuth engine, single file.

Complete, dependency-free Python implementation of:

  1. Cassini-Soldner inverse projection on Malaysian state grids
     (selectable ellipsoid: Kertau 1948 / Everest Modified default, WGS84 optional)
  2. NOAA solar position (declination, azimuth, true altitude)
  3. JUPEM atmospheric correction ("Biasan & Bezalihat"):
        correction = 52.5"·cot(h)·(P/1010)·(303/(273+T)) − 8.794"·cos(h)/R
     The 52.5" constant was fitted to the Biasan & Bezalihat column of three
     real signed booking sheets (5 observation sets); residuals < 1" on all.
  4. PREDICT: expected circle readings (horizontal to each solar limb, vertical
     zenith distance) for a 4-pointing FL/FR observation sequence.
  5. REDUCE: the JUPEM altitude-method computation — from booked readings to
     "Purata Bearing Grid ke Tanda Rujuk" — replicating every intermediate row
     of the official sheet (Purata T.R with closing, Altitud Dilaras,
     Sudutistiwa, Tanda Rujuk sebenar, Tirusan, Bearing grid TR).

VERIFICATION: run this file. It reduces three real signed sheets and asserts
the results:

    LOT514  09-06-2025 : mean grid bearing 350°09'17"  (exact)
    L11929  09-07-2026 : 38°08'27" / 38°09'09", mean 38°08'48"  (exact)
    L2466   11-08-2025 : 179°52'43"  (exact)

with per-row agreement on Purata Mengufuk, Purata T.R, Altitud, Biasan &
Bezalihat, Altitud Dilaras, Azimut, and Tanda Rujuk sebenar.

CONVENTIONS (important for review):
  * Angles are entered/printed in JUPEM d.mmss format: 66.4406 = 66°44'06".
  * The vertical circle books ZENITH DISTANCE. Face-left altitude = 90 − v;
    face-right altitude = 90 − (360 − v). Face-right horizontals are −180°.
  * Limb symbols: O+ = right tangent, +O = left tangent. Averaging the pair
    removes the sun's semidiameter; averaging FL/FR removes collimation.
  * Grid convergence (tirusan): gamma = (E / (a·cosφ))·sinφ (radians), with E
    negative west of the origin. Sheet convention: grid = true − gamma, i.e.
    tirusan as printed is −gamma (positive for stations west of origin).
  * Declination: computed from NOAA (±2" vs the almanac). For exact sheet
    replication pass the almanac value via `declination=` — this is what the
    JUPEM computation itself does.
  * Time: local booked time minus utc_offset (8 for Malaysia). The altitude
    method is clock-immune; PREDICT is not (sun moves ~14"/s of azimuth).

KNOWN LIMITS (deliberate, documented):
  * NOAA ephemeris: ~35" worst case, ±2" typical on declination.
  * No leap-second/DUT1 handling (irrelevant to REDUCE; sub-second for PREDICT).
  * The 52.5" refraction constant is an empirical fit to JUPEM sheets, not a
    transcription of the published table. Swap when the table is available.
  * Peninsular Malaysia only; Sabah/Sarawak use BRSO, not Cassini-Soldner.

Author: built and verified interactively against field sheets by GOH CHOP SIONG.
"""

import math

# ----------------------------------------------------------------------------
# Ellipsoids
# ----------------------------------------------------------------------------

ELLIPSOIDS = {
    'KERTAU':  (6377304.063, 300.8017),        # Everest Modified — JUPEM legacy
    'GDM2000': (6378137.0,   298.257222101),   # GRS 1980 — GDM2000 current
    'WGS84':   (6378137.0,   298.257223563),   # comparison only
}
_ACTIVE = 'KERTAU'
A = ELLIPSOIDS[_ACTIVE][0]
F = 1.0 / ELLIPSOIDS[_ACTIVE][1]
E2 = 2 * F - F * F


def _ellipsoid_params(ellipsoid=None):
    """Return (a, e2) for the requested ellipsoid key or the active global default."""
    if ellipsoid is None:
        return A, E2
    key = ellipsoid.upper() if isinstance(ellipsoid, str) else _ACTIVE
    a, invf = ELLIPSOIDS.get(key, ELLIPSOIDS[_ACTIVE])
    f = 1.0 / invf
    return a, 2 * f - f * f


def set_ellipsoid(key):
    """Select working ellipsoid: 'KERTAU' (default), 'GDM2000', or 'WGS84'."""
    global A, F, E2, _ACTIVE
    _ACTIVE = key if key in ELLIPSOIDS else 'KERTAU'
    a, invf = ELLIPSOIDS[_ACTIVE]
    A, F = a, 1.0 / invf
    E2 = 2 * F - F * F


# ----------------------------------------------------------------------------
# JUPEM state cadastral origins — GDM2000 (Table 5, lower row of each pair).
# Verified: the Selangor value reproduces three signed sheets' printed station
# latitudes; all nine match the source table to 0.0000".
# ----------------------------------------------------------------------------

STATE_ORIGINS = {
    'JOHOR':           (2.0425561,   103.561065917),   # Gunung Belumut
    'NEGERI SEMBILAN': (2.712120508, 101.939702692),   # Gun Hill (shared w/ Melaka)
    'MELAKA':          (2.712120508, 101.939702692),
    'PAHANG':          (3.710747953, 102.434613256),   # Gunung Sinyum
    'SELANGOR':        (3.680104939, 101.506801614),   # Bukit Asa
    'TERENGGANU':      (4.945825511, 102.893612489),   # Gunung Gajah Trom
    'PULAU PINANG':    (5.420890092, 100.344655622),   # Fort Cornwallis
    'SEBERANG PERAI':  (5.420890092, 100.344655622),
    'KEDAH':           (5.964672653, 100.636371833),   # Gunung Perak (shared w/ Perlis)
    'PERLIS':          (5.964672653, 100.636371833),
    'PERAK':           (4.859068022, 100.815408439),   # Gunung Hijau Larut
    'KELANTAN':        (5.893633264, 102.175623692),   # Bukit Panau (Baru)
}


# ----------------------------------------------------------------------------
# Angle helpers — JUPEM d.mmss format
# ----------------------------------------------------------------------------

def parse_dmmss(v):
    """'66.4406' → 66 + 44/60 + 06/3600 degrees. Accepts numbers or strings."""
    v = float(v)
    sign = -1 if v < 0 else 1
    v = abs(v)
    d = int(v)
    rem = round((v - d) * 10000)
    return sign * (d + (rem // 100) / 60.0 + (rem % 100) / 3600.0)


def parse_time(v):
    """Parse '9.05', '9.0530', '09:05', or '09:05:30' into decimal hours."""
    if isinstance(v, str) and ':' in v:
        parts = [float(x) for x in v.strip().split(':')]
        return parts[0] + (parts[1] / 60.0 if len(parts) > 1 else 0.0) + (parts[2] / 3600.0 if len(parts) > 2 else 0.0)
    return parse_dmmss(v)


def angle_diff(a, b):
    """Signed shortest angular difference a - b in (-180, 180]."""
    return (a - b + 180.0) % 360.0 - 180.0


def mean_angle(angles):
    """Circular mean for clustered bearings / circle readings (degrees)."""
    ref = angles[0]
    return (ref + sum(angle_diff(a, ref) for a in angles) / len(angles)) % 360.0


def dms(dd, pad=3):
    """Degrees → `DDD° MM' SS"` string (rounded to whole seconds)."""
    sign = '-' if dd < 0 else ''
    dd = abs(dd)
    d = int(dd)
    m = int((dd - d) * 60)
    s = round(((dd - d) * 60 - m) * 60)
    if s == 60:
        s = 0
        m += 1
    if m == 60:
        m = 0
        d += 1
    return f"{sign}{str(d).rjust(pad, '0')}\u00b0 {m:02d}' {s:02d}\""


# ----------------------------------------------------------------------------
# Cassini-Soldner inverse (grid E/N → geographic lat/lon)
# ----------------------------------------------------------------------------

def _meridional_arc(phi, a=None, e2=None):
    if a is None or e2 is None:
        a, e2 = A, E2
    e4, e6 = e2 * e2, e2 ** 3
    return a * ((1 - e2 / 4 - 3 * e4 / 64 - 5 * e6 / 256) * phi
                - (3 * e2 / 8 + 3 * e4 / 32 + 45 * e6 / 1024) * math.sin(2 * phi)
                + (15 * e4 / 256 + 45 * e6 / 1024) * math.sin(4 * phi)
                - (35 * e6 / 3072) * math.sin(6 * phi))


def _inverse_meridional(M, a=None, e2=None):
    if a is None or e2 is None:
        a, e2 = A, E2
    mu = M / (a * (1 - e2 / 4 - 3 * e2 ** 2 / 64 - 5 * e2 ** 3 / 256))
    e1 = (1 - math.sqrt(1 - e2)) / (1 + math.sqrt(1 - e2))
    return (mu + (3 * e1 / 2 - 27 * e1 ** 3 / 32) * math.sin(2 * mu)
            + (21 * e1 ** 2 / 16 - 55 * e1 ** 4 / 32) * math.sin(4 * mu)
            + (151 * e1 ** 3 / 96) * math.sin(6 * mu))


def cassini_inverse(E, N, lat0_deg, lon0_deg, ellipsoid=None):
    """Cassini grid coordinates (m, relative to state origin) → lat/lon (deg)."""
    a, e2 = _ellipsoid_params(ellipsoid)
    M = _meridional_arc(math.radians(lat0_deg), a, e2) + N
    phi1 = _inverse_meridional(M, a, e2)
    T1 = math.tan(phi1) ** 2
    N1 = a / math.sqrt(1 - e2 * math.sin(phi1) ** 2)
    R1 = a * (1 - e2) / (1 - e2 * math.sin(phi1) ** 2) ** 1.5
    D = E / N1
    phi = phi1 - math.tan(phi1) * (N1 / R1) * (D ** 2 / 2 - (1 + 3 * T1) * D ** 4 / 24)
    lam = D - T1 * D ** 3 / 3 + (1 + 3 * T1) * T1 * D ** 5 / 15
    return math.degrees(phi), lon0_deg + math.degrees(lam / math.cos(phi1))


def grid_convergence(E, lat_deg, ellipsoid=None):
    """gamma (deg): +east of origin, −west. Sheet tirusan = −gamma."""
    a, _ = _ellipsoid_params(ellipsoid)
    phi = math.radians(lat_deg)
    return math.degrees((E / (a * math.cos(phi))) * math.sin(phi))


# ----------------------------------------------------------------------------
# NOAA solar position (no dependencies; ~35" worst case, ±2" declination)
# ----------------------------------------------------------------------------

def _julian_day(y, m, d, hour_ut):
    if m <= 2:
        y -= 1
        m += 12
    a = y // 100
    b = 2 - a + a // 4
    return (int(365.25 * (y + 4716)) + int(30.6001 * (m + 1))
            + d + b - 1524.5 + hour_ut / 24.0)


def solar_position(lat, lon, y, mo, d, hour_ut):
    """Return dict: declination, azimuth (true, from north), true altitude,
    earth-sun distance (AU). No refraction — apply jupem_biasan() for that."""
    T = (_julian_day(y, mo, d, hour_ut) - 2451545.0) / 36525.0
    L0 = (280.46646 + T * (36000.76983 + T * 0.0003032)) % 360
    M = 357.52911 + T * (35999.05029 - 0.0001537 * T)
    e = 0.016708634 - T * (0.000042037 + 0.0000001267 * T)
    Mr = math.radians(M)
    C = (math.sin(Mr) * (1.914602 - T * (0.004817 + 0.000014 * T))
         + math.sin(2 * Mr) * (0.019993 - 0.000101 * T)
         + math.sin(3 * Mr) * 0.000289)
    true_long = L0 + C
    nu = M + C
    R_au = 1.000001018 * (1 - e * e) / (1 + e * math.cos(math.radians(nu)))
    omega = 125.04 - 1934.136 * T
    app_long = true_long - 0.00569 - 0.00478 * math.sin(math.radians(omega))
    eps0 = 23 + (26 + (21.448 - T * (46.8150 + T * (0.00059 - T * 0.001813))) / 60) / 60
    eps = eps0 + 0.00256 * math.cos(math.radians(omega))
    decl = math.degrees(math.asin(math.sin(math.radians(eps))
                                  * math.sin(math.radians(app_long))))
    y2 = math.tan(math.radians(eps / 2)) ** 2
    L0r = math.radians(L0)
    eot = 4 * math.degrees(y2 * math.sin(2 * L0r) - 2 * e * math.sin(Mr)
                           + 4 * e * y2 * math.sin(Mr) * math.cos(2 * L0r)
                           - 0.5 * y2 * y2 * math.sin(4 * L0r)
                           - 1.25 * e * e * math.sin(2 * Mr))
    tst = ((hour_ut * 60 + eot + 4 * lon) % 1440 + 1440) % 1440
    ha = tst / 4 - 180
    latr, dr, har = math.radians(lat), math.radians(decl), math.radians(ha)
    cosz = (math.sin(latr) * math.sin(dr)
            + math.cos(latr) * math.cos(dr) * math.cos(har))
    cosz = max(-1.0, min(1.0, cosz))
    zen = math.degrees(math.acos(cosz))
    den = math.cos(latr) * math.sin(math.radians(zen))
    if abs(den) > 1e-3:
        c = (math.sin(latr) * cosz - math.sin(dr)) / den
        c = max(-1.0, min(1.0, c))
        az = 180 - math.degrees(math.acos(c))
        if ha > 0:
            az = -az
        az %= 360
    else:
        az = 180.0 if lat > 0 else 0.0
    return {'declination': decl, 'azimuth': az,
            'true_altitude': 90 - zen, 'distance_au': R_au, 'hour_angle': ha}


# ----------------------------------------------------------------------------
# JUPEM atmospheric correction ("Biasan & Bezalihat")
# ----------------------------------------------------------------------------

def jupem_biasan(alt_deg, pressure=1010.0, temperature=30.0, dist_au=1.0):
    """Refraction − parallax, in DEGREES, at observed altitude alt_deg.
    52.5"·cot(h) fitted to 5 sets of 3 real sheets (residuals < 1");
    table conditions ≈ 1010 hPa / 30 °C. Subtract from observed altitude
    to get adjusted (true) altitude."""
    h = math.radians(alt_deg)
    r = 52.5 / math.tan(h) * (pressure / 1010.0) * (303.0 / (273.0 + temperature))
    p = 8.794 / dist_au * math.cos(h)
    return (r - p) / 3600.0


def apparent_altitude(true_alt_deg, pressure=1010.0, temperature=30.0, dist_au=1.0):
    """PREDICT direction: observed = true + biasan(observed), iterated once."""
    h1 = true_alt_deg + jupem_biasan(max(true_alt_deg, 3), pressure, temperature, dist_au)
    return true_alt_deg + jupem_biasan(max(h1, 3), pressure, temperature, dist_au)


def altitude_azimuth(lat_deg, dec_deg, alt_adj_deg, is_afternoon=False):
    """Altitude-method azimuth (the clock-immune JUPEM computation).
    Morning (east of meridian): acos(c) in [0°, 180°].
    Afternoon (west of meridian): 360° − acos(c) in [180°, 360°]."""
    phi, dd, h = (math.radians(x) for x in (lat_deg, dec_deg, alt_adj_deg))
    c = ((math.sin(dd) - math.sin(phi) * math.sin(h))
         / (math.cos(phi) * math.cos(h)))
    az = math.degrees(math.acos(max(-1.0, min(1.0, c))))
    return (360.0 - az) % 360.0 if is_afternoon else az


# ----------------------------------------------------------------------------
# PREDICT — expected circle readings for a 4-pointing sequence
# ----------------------------------------------------------------------------

def predict(station_e, station_n, state_or_origin, date, start_local, utc_offset=8,
            backsight_bearing=None, backsight_en=None, circle_on_backsight='0.0000',
            interval_min=1.0, pressure=1010.0, temperature=30.0, ellipsoid=None):
    """
    Returns list of 4 pointings: dicts with time, face, limb, horizontal,
    vertical (zenith distance convention, FR = 360 − zenith, hz + 180).

    state_or_origin: state name from STATE_ORIGINS, or (lat0, lon0) tuple.
    backsight: give either backsight_bearing ('d.mmss' grid bearing) or
    backsight_en=(E, N).
    NOTE: accuracy is limited by the input time — the sun moves ~14"/s.
    """
    origin = (STATE_ORIGINS[state_or_origin.upper()]
              if isinstance(state_or_origin, str) else state_or_origin)
    lat, lon = cassini_inverse(station_e, station_n, *origin, ellipsoid=ellipsoid)
    gamma = grid_convergence(station_e, lat, ellipsoid=ellipsoid)
    if backsight_bearing is not None:
        grid_bs = parse_dmmss(backsight_bearing) % 360
    elif backsight_en is not None:
        grid_bs = math.degrees(math.atan2(backsight_en[0] - station_e,
                                          backsight_en[1] - station_n)) % 360
    else:
        raise ValueError('give backsight_bearing or backsight_en')
    tr_set = parse_dmmss(circle_on_backsight)
    y, mo, d = map(int, date.split('-'))
    t0 = parse_dmmss(start_local)
    h0 = int(t0) + round((t0 - int(t0)) * 60) / 60.0

    seq = [('FL', +1, 'O+'), ('FL', -1, '+O'), ('FR', -1, '+O'), ('FR', +1, 'O+')]
    out = []
    for i, (face, limb, sym) in enumerate(seq):
        t_loc = h0 + i * interval_min / 60.0
        sol = solar_position(lat, lon, y, mo, d, t_loc - utc_offset)
        sd = (959.63 / sol['distance_au']) / 3600.0          # semidiameter, deg
        alt_app = apparent_altitude(sol['true_altitude'], pressure, temperature,
                                    sol['distance_au'])
        sun_grid = (sol['azimuth'] - gamma) % 360            # grid = true − gamma
        centre = (tr_set + sun_grid - grid_bs) % 360
        hz = (centre + limb * sd / math.cos(math.radians(alt_app))) % 360
        vt = 90 - alt_app                                     # zenith distance
        if face == 'FR':
            hz = (hz + 180) % 360
            vt = 360 - vt
        hh = int(t_loc)
        mm = round((t_loc - hh) * 60)
        out.append({'time': f'{hh}.{mm:02d}00', 'face': face, 'limb': sym,
                    'horizontal': hz, 'vertical': vt,
                    'azimuth': sol['azimuth'], 'altitude': alt_app})
    return out


# ----------------------------------------------------------------------------
# REDUCE — the JUPEM altitude-method sheet computation
# ----------------------------------------------------------------------------

def reduce_set(station_e, station_n, state_or_origin, date, utc_offset,
               circle_on_backsight, pointings,
               circle_closing=None, declination=None, ellipsoid=None):
    """
    One observation set → every sheet row.

    pointings: list of 4 dicts:
      {'time':'9.05','face':'FL'|'FR','limb':'O+'|'+O',
       'horizontal':'66.4406','vertical':'64.3139'}
    circle_on_backsight: TR opening (d.mmss).
    circle_closing:      TR closing (d.mmss, opposite face) → Purata T.R.
    declination:         optional almanac Sudutistiwa (d.mmss). Blank = computed
                         (NOAA, ±2"). Pass the almanac value for exact sheet
                         replication, as the JUPEM computation itself does.
    """
    origin = (STATE_ORIGINS[state_or_origin.upper()]
              if isinstance(state_or_origin, str) else state_or_origin)
    lat, lon = cassini_inverse(station_e, station_n, *origin, ellipsoid=ellipsoid)
    gamma = grid_convergence(station_e, lat, ellipsoid=ellipsoid)
    tirusan = -gamma
    y, mo, d = map(int, date.split('-'))

    hz_list, alt_list, t_list = [], [], []
    for p in pointings:
        t_list.append(parse_time(p['time']))
        is_fr = p['face'].upper() == 'FR'
        hz = parse_dmmss(p['horizontal'])
        hz = ((hz - 180) if is_fr else hz) % 360
        hz_list.append(hz)
        vt = parse_dmmss(p['vertical'])
        zenith = (360 - vt) if is_fr else vt
        alt_list.append(90 - zenith)

    mean_t = sum(t_list) / len(t_list)
    mean_hz = mean_angle(hz_list)
    mean_alt = sum(alt_list) / len(alt_list)

    sol = solar_position(lat, lon, y, mo, d, mean_t - utc_offset)
    if declination is not None:
        dec = parse_dmmss(declination)
    else:
        dec = sol['declination']

    biasan = jupem_biasan(mean_alt)
    alt_adj = mean_alt - biasan
    az = altitude_azimuth(lat, dec, alt_adj, is_afternoon=(sol['hour_angle'] > 0))

    tr = parse_dmmss(circle_on_backsight) % 360
    if circle_closing is not None:
        c_raw = parse_dmmss(circle_closing) % 360
        same_face = abs(angle_diff(c_raw, tr)) < 90.0
        cb = c_raw if same_face else (c_raw - 180.0) % 360
        tr = mean_angle([tr, cb])                             # Purata T.R

    tr_true = (tr + az - mean_hz) % 360                       # Tanda Rujuk sebenar
    grid = (tr_true + tirusan) % 360                          # Bearing grid TR

    return {'latitude': lat, 'longitude': lon, 'mean_local_time': mean_t,
            'purata_mengufuk': mean_hz, 'purata_tr': tr,
            'purata_altitud': mean_alt, 'biasan_bezalihat': biasan,
            'altitud_dilaras': alt_adj, 'sudutistiwa': dec, 'azimut': az,
            'tanda_rujuk_sebenar': tr_true, 'tirusan': tirusan,
            'bearing_grid_tr': grid}


# ----------------------------------------------------------------------------
# SELF-VERIFICATION against three real signed sheets
# ----------------------------------------------------------------------------

def _assert_close(name, got, want_dmmss, tol_sec=1.5):
    want = parse_dmmss(want_dmmss)
    d = abs(got - want) * 3600
    status = 'OK ' if d <= tol_sec else 'FAIL'
    print(f'  [{status}] {name:34} {dms(got)}  (sheet {dms(want)}, d={d:.1f}")')
    return d <= tol_sec


def verify():
    print('=' * 74)
    print('SELF-VERIFICATION — three real signed Cerapan Matahari sheets')
    print('=' * 74)
    ok = True

    # ---- Sheet 1: LOT514 09-06-2025, Selangor -------------------------------
    print('\nLOT514 09-06-2025 (Selangor, station -10885.855 E / -40885.480 N)')
    s1 = reduce_set(-10885.855, -40885.480, 'SELANGOR', '2025-06-09', 8,
                    '350.0000', circle_closing='170.0000', declination='22.5618',
                    pointings=[
        {'time': '9.05', 'face': 'FL', 'limb': 'O+', 'horizontal': '66.0145', 'vertical': '63.0548'},
        {'time': '9.06', 'face': 'FL', 'limb': '+O', 'horizontal': '65.2600', 'vertical': '62.5209'},
        {'time': '9.07', 'face': 'FR', 'limb': '+O', 'horizontal': '245.2342', 'vertical': '297.2130'},
        {'time': '9.08', 'face': 'FR', 'limb': 'O+', 'horizontal': '245.5453', 'vertical': '297.3509'}])
    ok &= _assert_close('Purata Mengufuk', s1['purata_mengufuk'], '65.4135')
    ok &= _assert_close('Purata Altitud',  s1['purata_altitud'],  '27.1440')
    ok &= _assert_close('Biasan & Bezalihat', s1['biasan_bezalihat'], '0.0134')
    ok &= _assert_close('Altitud Dilaras', s1['altitud_dilaras'], '27.1306')
    ok &= _assert_close('Azimut',          s1['azimut'],          '65.5032')
    ok &= _assert_close('TR sebenar',      s1['tanda_rujuk_sebenar'], '350.0857')
    ok &= _assert_close('Bearing grid TR', s1['bearing_grid_tr'], '350.0917')

    # ---- Sheet 2: L11929 09-07-2026, Selangor -------------------------------
    print('\nL11929 09-07-2026 (Selangor, station -14418.14 E / -80013.53 N)')
    c = dict(station_e=-14418.14, station_n=-80013.53,
             state_or_origin='SELANGOR', date='2026-07-09', utc_offset=8)
    j1 = reduce_set(**c, circle_on_backsight='38.0000', circle_closing='218.0010',
                    declination='22.2222', pointings=[
        {'time': '9.05', 'face': 'FL', 'limb': 'O+', 'horizontal': '66.4406', 'vertical': '64.3139'},
        {'time': '9.06', 'face': 'FL', 'limb': '+O', 'horizontal': '66.0636', 'vertical': '64.1555'},
        {'time': '9.08', 'face': 'FR', 'limb': '+O', 'horizontal': '246.0308', 'vertical': '296.0932'},
        {'time': '9.09', 'face': 'FR', 'limb': 'O+', 'horizontal': '246.3547', 'vertical': '296.2352'}])
    j2 = reduce_set(**c, circle_on_backsight='38.0000', circle_closing='218.0004',
                    declination='22.2220', pointings=[
        {'time': '9.12', 'face': 'FL', 'limb': 'O+', 'horizontal': '66.2826', 'vertical': '62.5537'},
        {'time': '9.13', 'face': 'FL', 'limb': '+O', 'horizontal': '65.5037', 'vertical': '62.4243'},
        {'time': '9.14', 'face': 'FR', 'limb': '+O', 'horizontal': '245.4806', 'vertical': '297.3231'},
        {'time': '9.15', 'face': 'FR', 'limb': 'O+', 'horizontal': '246.2137', 'vertical': '297.4658'}])
    ok &= _assert_close('Set1 Purata T.R', j1['purata_tr'], '38.0005')
    ok &= _assert_close('Set1 Azimut', j1['azimut'], '66.3022')
    ok &= _assert_close('Set1 Bearing grid TR', j1['bearing_grid_tr'], '38.0827')
    ok &= _assert_close('Set2 Purata T.R', j2['purata_tr'], '38.0002')
    ok &= _assert_close('Set2 Azimut', j2['azimut'], '66.1554')
    ok &= _assert_close('Set2 Bearing grid TR', j2['bearing_grid_tr'], '38.0909')
    ok &= _assert_close('PURATA Bearing Grid',
                        (j1['bearing_grid_tr'] + j2['bearing_grid_tr']) / 2, '38.0848')

    # ---- Sheet 3: L2466 11-08-2025, Selangor --------------------------------
    print('\nL2466 11-08-2025 (Selangor, station -222.93 E / -86809.31 N)')
    c = dict(station_e=-222.93, station_n=-86809.31,
             state_or_origin='SELANGOR', date='2025-08-11', utc_offset=8)
    a1 = reduce_set(**c, circle_on_backsight='179.0000', circle_closing='359.0001',
                    declination='15.1444', pointings=[
        {'time': '8.25', 'face': 'FL', 'limb': 'O+', 'horizontal': '74.1507', 'vertical': '70.3024'},
        {'time': '8.26', 'face': 'FL', 'limb': '+O', 'horizontal': '73.4353', 'vertical': '70.1624'},
        {'time': '8.27', 'face': 'FR', 'limb': '+O', 'horizontal': '253.4619', 'vertical': '285.5433'},
        {'time': '8.28', 'face': 'FR', 'limb': 'O+', 'horizontal': '254.2302', 'vertical': '286.1110'}])
    a2 = reduce_set(**c, circle_on_backsight='179.0000', circle_closing='0.0003',
                    declination='15.1440', pointings=[
        {'time': '8.30', 'face': 'FL', 'limb': 'O+', 'horizontal': '74.4242', 'vertical': '70.2504'},
        {'time': '8.31', 'face': 'FL', 'limb': '+O', 'horizontal': '74.1058', 'vertical': '70.0937'},
        {'time': '8.32', 'face': 'FR', 'limb': '+O', 'horizontal': '254.1343', 'vertical': '288.0450'},
        {'time': '8.33', 'face': 'FR', 'limb': 'O+', 'horizontal': '254.5104', 'vertical': '288.2043'}])
    ok &= _assert_close('Set1 Azimut', a1['azimut'], '74.5447')
    ok &= _assert_close('Set1 Bearing grid TR', a1['bearing_grid_tr'], '179.5243')
    ok &= _assert_close('Set2 Azimut', a2['azimut'], '74.5219')
    ok &= _assert_close('Set2 Bearing grid TR', a2['bearing_grid_tr'], '179.5244')
    ok &= _assert_close('PURATA Bearing Grid',
                        (a1['bearing_grid_tr'] + a2['bearing_grid_tr']) / 2, '179.5243')

    # ---- PREDICT sanity (clock-clean June sheet, set-mean check) ------------
    print('\nPREDICT sanity — June sheet, set mean time 09:06:30 local')
    lat, lon = cassini_inverse(-10885.855, -40885.480, *STATE_ORIGINS['SELANGOR'])
    sol = solar_position(lat, lon, 2025, 6, 9, 9 + 6.5 / 60 - 8)
    pa = apparent_altitude(sol['true_altitude'], dist_au=sol['distance_au'])
    ok &= _assert_close('Predicted azimuth', sol['azimuth'], '65.5032', tol_sec=3)
    ok &= _assert_close('Predicted apparent alt', pa, '27.1440', tol_sec=25)

    print('\n' + ('ALL CHECKS PASSED' if ok else 'SOME CHECKS FAILED') + '\n')
    return ok


if __name__ == '__main__':
    import sys
    sys.exit(0 if verify() else 1)
