import math

def julian_day(y, m, d, hour_ut):
    if m <= 2:
        y -= 1; m += 12
    A = y // 100
    B = 2 - A + A // 4
    jd = int(365.25*(y+4716)) + int(30.6001*(m+1)) + d + B - 1524.5 + hour_ut/24.0
    return jd

def solar_position(lat, lon, y, mo, d, hour_ut, pressure=1010.0, temperature=25.0):
    jd = julian_day(y, mo, d, hour_ut)
    T = (jd - 2451545.0) / 36525.0
    L0 = (280.46646 + T*(36000.76983 + T*0.0003032)) % 360
    M = 357.52911 + T*(35999.05029 - 0.0001537*T)
    e = 0.016708634 - T*(0.000042037 + 0.0000001267*T)
    Mr = math.radians(M)
    C = (math.sin(Mr)*(1.914602 - T*(0.004817 + 0.000014*T))
         + math.sin(2*Mr)*(0.019993 - 0.000101*T)
         + math.sin(3*Mr)*0.000289)
    true_long = L0 + C
    omega = 125.04 - 1934.136*T
    app_long = true_long - 0.00569 - 0.00478*math.sin(math.radians(omega))
    eps0 = 23 + (26 + (21.448 - T*(46.8150 + T*(0.00059 - T*0.001813)))/60)/60
    eps = eps0 + 0.00256*math.cos(math.radians(omega))
    decl = math.degrees(math.asin(math.sin(math.radians(eps))*math.sin(math.radians(app_long))))
    # equation of time (minutes)
    y2 = math.tan(math.radians(eps/2))**2
    L0r = math.radians(L0)
    eot = 4*math.degrees(y2*math.sin(2*L0r) - 2*e*math.sin(Mr)
          + 4*e*y2*math.sin(Mr)*math.cos(2*L0r)
          - 0.5*y2*y2*math.sin(4*L0r) - 1.25*e*e*math.sin(2*Mr))
    tst = (hour_ut*60 + eot + 4*lon) % 1440   # true solar time, minutes
    ha = tst/4 - 180 if tst/4 >= 0 else tst/4 + 180
    if tst/4 < 180:
        ha = tst/4 - 180
    else:
        ha = tst/4 - 180
    latr = math.radians(lat); declr = math.radians(decl); har = math.radians(ha)
    cosz = math.sin(latr)*math.sin(declr) + math.cos(latr)*math.cos(declr)*math.cos(har)
    cosz = max(-1, min(1, cosz))
    zen = math.degrees(math.acos(cosz))
    az_denom = math.cos(latr)*math.sin(math.radians(zen))
    if abs(az_denom) > 0.001:
        az_rad = (math.sin(latr)*math.cos(math.radians(zen)) - math.sin(declr)) / az_denom
        az_rad = max(-1, min(1, az_rad))
        azimuth = 180 - math.degrees(math.acos(az_rad))
        if ha > 0:
            azimuth = -azimuth
        azimuth %= 360
    else:
        azimuth = 180.0 if lat > 0 else 0.0
    # refraction
    el = 90 - zen
    if el > 85:
        ref = 0
    elif el > 5:
        te = math.tan(math.radians(el))
        ref = 58.1/te - 0.07/te**3 + 0.000086/te**5
    elif el > -0.575:
        ref = 1735 + el*(-518.2 + el*(103.4 + el*(-12.79 + el*0.711)))
    else:
        ref = -20.774/math.tan(math.radians(el))
    ref = ref/3600 * (pressure/1010.0) * (283.0/(273.0+temperature))
    el_app = el + ref
    return {'solar_altitude_apparent': el_app, 'solar_azimuth': azimuth,
            'declination': decl, 'zenith': 90 - el_app}
