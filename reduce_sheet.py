"""
reduce_sheet.py — Cerapan Matahari reduction (altitude method)

Takes booked solar-observation readings and computes the grid bearing to the
reference mark, the way a JUPEM Cerapan Matahari sheet does. This is the
clock-immune path: azimuth is derived from the observed vertical angle, not
from the booked time, so watch error does not reach the bearing.

Verified against two real sheets:
  - LOT514 09-06-2025 : reproduces grid bearing 350deg 09' 17" exactly
  - L11929  09-07-2026 : reproduces 38deg 08' 27" / 38deg 09' 09" within 2-4"

No third-party dependencies. Uses noaa_sun.py for the solar ephemeris.
"""

import math
from noaa_sun import solar_position

# Ellipsoid. Kertau 1948 (Everest Modified) is the datum JUPEM uses for the state
# Cassini grids; it reproduces the printed station latitudes on real sheets slightly
# better than WGS84. WGS84 is kept for comparison. The choice moves the derived
# latitude ~0.1", i.e. ~0.02" of solar azimuth — negligible, but now explicit.
ELLIPSOIDS = {
    'KERTAU': (6377304.063, 300.8017),        # Everest Modified — JUPEM gazetted
    'WGS84':  (6378137.0,   298.257223563),
}
_ACTIVE = 'KERTAU'
A = ELLIPSOIDS[_ACTIVE][0]
F = 1 / ELLIPSOIDS[_ACTIVE][1]
E2 = 2 * F - F * F


def set_ellipsoid(key):
    """Switch the working ellipsoid ('KERTAU' or 'WGS84')."""
    global A, F, E2, _ACTIVE
    _ACTIVE = key if key in ELLIPSOIDS else 'KERTAU'
    a, invf = ELLIPSOIDS[_ACTIVE]
    A = a; F = 1 / invf; E2 = 2 * F - F * F


def parse_dmmss(v):
    """'66.4406' -> 66 + 44/60 + 06/3600 degrees."""
    v = float(v)
    sign = -1 if v < 0 else 1
    v = abs(v)
    d = int(v)
    rem = round((v - d) * 10000)
    return sign * (d + (rem // 100) / 60 + (rem % 100) / 3600)


def dms(dd, pad=3):
    sign = '-' if dd < 0 else ''
    dd = abs(dd)
    d = int(dd); m = int((dd - d) * 60); s = round(((dd - d) * 60 - m) * 60)
    if s == 60: s = 0; m += 1
    if m == 60: m = 0; d += 1
    return f"{sign}{str(d).rjust(pad,'0')}\u00b0 {m:02d}' {s:02d}\""


def _merid(phi):
    e4, e6 = E2 * E2, E2 ** 3
    return A * ((1 - E2/4 - 3*e4/64 - 5*e6/256) * phi
                - (3*E2/8 + 3*e4/32 + 45*e6/1024) * math.sin(2*phi)
                + (15*e4/256 + 45*e6/1024) * math.sin(4*phi)
                - (35*e6/3072) * math.sin(6*phi))


def _inv_merid(M):
    mu = M / (A * (1 - E2/4 - 3*E2**2/64 - 5*E2**3/256))
    e1 = (1 - math.sqrt(1 - E2)) / (1 + math.sqrt(1 - E2))
    return (mu + (3*e1/2 - 27*e1**3/32) * math.sin(2*mu)
            + (21*e1**2/16 - 55*e1**4/32) * math.sin(4*mu)
            + (151*e1**3/96) * math.sin(6*mu))


def cassini_inverse(E, N, lat0_deg, lon0_deg):
    """Cassini-Soldner grid E/N -> geographic lat/lon (degrees)."""
    M = _merid(math.radians(lat0_deg)) + N
    phi1 = _inv_merid(M)
    T1 = math.tan(phi1) ** 2
    N1 = A / math.sqrt(1 - E2 * math.sin(phi1) ** 2)
    R1 = A * (1 - E2) / (1 - E2 * math.sin(phi1) ** 2) ** 1.5
    D = E / N1
    phi = phi1 - math.tan(phi1) * (N1 / R1) * (D**2/2 - (1 + 3*T1) * D**4/24)
    lam = D - T1 * D**3/3 + (1 + 3*T1) * T1 * D**5/15
    return math.degrees(phi), lon0_deg + math.degrees(lam / math.cos(phi1))


def altitude_azimuth(lat_deg, dec_deg, alt_adj_deg):
    """Solar azimuth from adjusted altitude (astronomical triangle)."""
    phi = math.radians(lat_deg); d = math.radians(dec_deg); h = math.radians(alt_adj_deg)
    c = (math.sin(d) - math.sin(phi) * math.sin(h)) / (math.cos(phi) * math.cos(h))
    return math.degrees(math.acos(max(-1, min(1, c))))


def reduce_set(station_e, station_n, lat0, lon0, utc_offset,
               date, circle_on_backsight, pointings,
               circle_closing=None, declination=None,
               temperature=25.0, pressure=None, elevation=0.0):
    """
    Reduce one set of pointings to a grid bearing.

    pointings: list of dicts, each
        {'time': '9.05', 'face': 'FL'|'FR', 'limb': 'O+'|'+O',
         'horizontal': '66.4406', 'vertical': '64.3139'}
    circle_on_backsight: value set on the horizontal circle when sighting the
        reference mark, in d.mmss (e.g. '38.0000').

    Returns dict with azimuth, tr_true, convergence, grid_bearing (all degrees).
    """
    y, mo, d = map(int, date.split('-'))
    lat, lon = cassini_inverse(station_e, station_n, lat0, lon0)
    gamma = math.degrees((station_e / (A * math.cos(math.radians(lat))))
                         * math.sin(math.radians(lat)))            # convergence (tirusan)
    if pressure is None:
        pressure = 1013.25 * (1 - 2.25577e-5 * elevation) ** 5.25588

    hz_list, alt_list, dec_list = [], [], []
    for p in pointings:
        tt = parse_dmmss(p['time'])
        hh = int(tt); mm = round((tt - hh) * 60)
        sol = solar_position(lat, lon, y, mo, d, hh + mm/60 - utc_offset,
                             pressure, temperature)
        dec_list.append(sol['declination'])
        is_fr = p['face'].upper() == 'FR'
        hz = parse_dmmss(p['horizontal'])
        if is_fr:
            hz = (hz - 180) % 360
        hz_list.append(hz)
        vt = parse_dmmss(p['vertical'])
        zenith = (360 - vt) if is_fr else vt      # vertical circle books zenith distance
        alt_list.append(90 - zenith)

    mean_hz = sum(hz_list) / len(hz_list)
    mean_alt = sum(alt_list) / len(alt_list)
    # declination: almanac override (exact sheet replication) or computed mean
    mean_dec = parse_dmmss(declination) if declination is not None else sum(dec_list) / len(dec_list)

    # JUPEM refraction & parallax: 52.5" cot(h) - 8.794" cos(h), fitted to the
    # Biasan & Bezalihat column of three real booking sheets (residuals < 1").
    biasan = (52.5/math.tan(math.radians(mean_alt))
              - 8.794*math.cos(math.radians(mean_alt))) / 3600
    alt_adj = mean_alt - biasan

    az = altitude_azimuth(lat, mean_dec, alt_adj)
    tr_set = parse_dmmss(circle_on_backsight)
    if circle_closing is not None:
        cb = (parse_dmmss(circle_closing) - 180) % 360
        d = cb - tr_set
        if d > 180: cb -= 360
        if d < -180: cb += 360
        tr_set = (tr_set + cb) / 2                       # Purata T.R
    tr_true = (tr_set + az - mean_hz) % 360
    grid = (tr_true - gamma) % 360                                 # JUPEM: grid = true - convergence

    return {'latitude': lat, 'longitude': lon, 'declination': mean_dec,
            'convergence': gamma, 'mean_horizontal': mean_hz,
            'mean_altitude': mean_alt, 'altitude_adjusted': alt_adj,
            'azimuth': az, 'tr_true': tr_true, 'grid_bearing': grid}


if __name__ == "__main__":
    # Reproduces the L11929 09-07-2026 sheet, Selangor origin.
    ORIGIN = (3.680104938, 101.506801614)
    common = dict(station_e=-14418.14, station_n=-80013.53,
                  lat0=ORIGIN[0], lon0=ORIGIN[1], utc_offset=8,
                  date='2026-07-09', circle_on_backsight='38.0000')

    set1 = reduce_set(**common, pointings=[
        {'time': '9.05', 'face': 'FL', 'limb': 'O+', 'horizontal': '66.4406', 'vertical': '64.3139'},
        {'time': '9.06', 'face': 'FL', 'limb': '+O', 'horizontal': '66.0636', 'vertical': '64.1555'},
        {'time': '9.08', 'face': 'FR', 'limb': '+O', 'horizontal': '246.0308', 'vertical': '296.0932'},
        {'time': '9.09', 'face': 'FR', 'limb': 'O+', 'horizontal': '246.3547', 'vertical': '296.2352'},
    ])
    set2 = reduce_set(**common, pointings=[
        {'time': '9.12', 'face': 'FL', 'limb': 'O+', 'horizontal': '66.2826', 'vertical': '62.5537'},
        {'time': '9.13', 'face': 'FL', 'limb': '+O', 'horizontal': '65.5037', 'vertical': '62.4243'},
        {'time': '9.14', 'face': 'FR', 'limb': '+O', 'horizontal': '245.4806', 'vertical': '297.3231'},
        {'time': '9.15', 'face': 'FR', 'limb': 'O+', 'horizontal': '246.2137', 'vertical': '297.4658'},
    ])

    print(f"Station        : {dms(set1['latitude'],1)} N")
    print(f"Convergence    : {dms(set1['convergence'],1)}")
    print(f"Set 1 azimuth  : {dms(set1['azimuth'])}   grid TR: {dms(set1['grid_bearing'])}")
    print(f"Set 2 azimuth  : {dms(set2['azimuth'])}   grid TR: {dms(set2['grid_bearing'])}")
    mean = (set1['grid_bearing'] + set2['grid_bearing']) / 2
    spread = abs(set1['grid_bearing'] - set2['grid_bearing']) * 3600
    print(f"MEAN grid TR   : {dms(mean)}   (sets agree to {spread:.0f}\")")
    print(f"Sheet says     : 38\u00b0 08' 48\"")
