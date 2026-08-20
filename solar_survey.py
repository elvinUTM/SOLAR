import math
from noaa_sun import solar_position

class SolarSurveyCalculator:
    def __init__(self):
        # JUPEM state cadastral origins, GDM2000 (Table 5, lower row of each pair)
        self.state_params = {
            'JOHOR':            {'lat0': 2.0425561,   'lon0': 103.561065917},
            'NEGERI SEMBILAN':  {'lat0': 2.712120508, 'lon0': 101.939702692},
            'MELAKA':           {'lat0': 2.712120508, 'lon0': 101.939702692},
            'PAHANG':           {'lat0': 3.710747953, 'lon0': 102.434613256},
            'SELANGOR':         {'lat0': 3.680104939, 'lon0': 101.506801614},
            'TERENGGANU':       {'lat0': 4.945825511, 'lon0': 102.893612489},
            'PULAU PINANG':     {'lat0': 5.420890092, 'lon0': 100.344655622},
            'SEBERANG PERAI':   {'lat0': 5.420890092, 'lon0': 100.344655622},
            'KEDAH':            {'lat0': 5.964672653, 'lon0': 100.636371833},
            'PERLIS':           {'lat0': 5.964672653, 'lon0': 100.636371833},
            'PERAK':            {'lat0': 4.859068022, 'lon0': 100.815408439},
            'KELANTAN':         {'lat0': 5.893633264, 'lon0': 102.175623692},
            'DEFAULT':          {'lat0': 3.0,         'lon0': 101.5}
        }
    def get_state_params(self, state='DEFAULT'):
        return self.state_params.get(state.upper(), self.state_params['DEFAULT'])
    def dd_to_dms(self, dd):
        deg = int(dd); minutes = (dd-deg)*60; mi = int(minutes); sec = (minutes-mi)*60
        return deg, mi, round(sec,1)
    def e_n_to_lat_lon(self, easting, northing, state='DEFAULT'):
        p = self.get_state_params(state)
        return self.cassini_to_lat_lon(easting, northing, p['lat0'], p['lon0'])
    def cassini_to_lat_lon(self, easting, northing, lat0_deg=3.0, lon0_deg=101.5):
        a = 6378137.0; f = 1/298.257223563; e2 = 2*f - f**2
        phi0 = math.radians(lat0_deg)
        M0 = self.meridional_distance(phi0, a, e2)
        M = M0 + northing
        phi1 = self.inverse_meridional(M, a, e2)
        T1 = math.tan(phi1)**2
        N1 = a / math.sqrt(1 - e2*math.sin(phi1)**2)
        R1 = a*(1-e2)/(1 - e2*math.sin(phi1)**2)**1.5
        D = easting / N1
        phi = phi1 - math.tan(phi1)*(N1/R1)*(D**2/2 - (1+3*T1)*D**4/24)
        lam = D - T1*D**3/3 + (1+3*T1)*T1*D**5/15
        lon = lon0_deg + math.degrees(lam/math.cos(phi1))
        return math.degrees(phi), lon
    def meridional_distance(self, phi, a, e2):
        e4=e2**2; e6=e2**3
        return a*((1-e2/4-3*e4/64-5*e6/256)*phi
                  -(3*e2/8+3*e4/32+45*e6/1024)*math.sin(2*phi)
                  +(15*e4/256+45*e6/1024)*math.sin(4*phi)
                  -(35*e6/3072)*math.sin(6*phi))
    def inverse_meridional(self, M, a, e2):
        mu = M/(a*(1-e2/4-3*e2**2/64-5*e2**3/256))
        e1 = (1-math.sqrt(1-e2))/(1+math.sqrt(1-e2))
        return (mu + (3*e1/2-27*e1**3/32)*math.sin(2*mu)
                + (21*e1**2/16-55*e1**4/32)*math.sin(4*mu)
                + (151*e1**3/96)*math.sin(6*mu))
    def grid_convergence(self, easting, northing, lon0_deg=101.5, lat_deg=3.0):
        phi = math.radians(lat_deg)
        dlon = easting/(6378137*math.cos(phi))
        return math.degrees(dlon*math.sin(phi))
    def calculate_solar_position(self, lat, lon, date_str, time_str, elevation=0, temperature=25, pressure=1010):
        y, mo, d = map(int, date_str.split('-'))
        hh, mm, ss = map(float, time_str.split(':'))
        hour_local = hh + mm/60 + ss/3600
        hour_ut = hour_local - 8.0   # same UTC+8 shift as original code
        if hour_ut < 0:
            hour_ut += 24
            # date rollback
            import datetime
            dt = datetime.date(y, mo, d) - datetime.timedelta(days=1)
            y, mo, d = dt.year, dt.month, dt.day
        return solar_position(lat, lon, y, mo, d, hour_ut, pressure, temperature)
    def compute_readings(self, station_e, station_n, ref_e=None, ref_n=None, date_str=None, time_str=None, state='SELANGOR'):
        lat, lon = self.e_n_to_lat_lon(station_e, station_n, state)
        solar = self.calculate_solar_position(lat, lon, date_str or '2025-06-09', time_str or '09:05:00')
        if ref_e is not None and ref_n is not None:
            grid_bearing = math.degrees(math.atan2(ref_e-station_e, ref_n-station_n)) % 360
        else:
            grid_bearing = 170.0
        convergence = self.grid_convergence(station_e, station_n, lat_deg=lat)
        true_bearing = (grid_bearing - convergence) % 360
        semidiam = 16/60
        return {
            'grid_bearing': grid_bearing,
            'grid_convergence': convergence,
            'true_bearing': true_bearing,
            'solar_azimuth': solar['solar_azimuth'],
            'solar_altitude': solar['solar_altitude_apparent'],
            'declination': solar['declination'],
            'right_tangent': (solar['solar_azimuth']+semidiam)%360,
            'left_tangent': (solar['solar_azimuth']-semidiam)%360,
            'latitude': lat, 'longitude': lon,
        }

def dms(dd, signed=False):
    s = '-' if dd < 0 else ''
    dd = abs(dd)
    d = int(dd); m = int((dd-d)*60); sec = ((dd-d)*60-m)*60
    return f"{s}{d}° {m:02d}' {sec:04.1f}\""

calc = SolarSurveyCalculator()
r = calc.compute_readings(
    station_e=-10885.855, station_n=-40885.480,
    ref_e=-10871.257, ref_n=-40965.563,
    date_str='2025-06-09', time_str='09:05:00', state='SELANGOR')

print(f"Station lat/lon : {r['latitude']:.6f}, {r['longitude']:.6f}")
print(f"Declination     : {dms(r['declination'])}")
print(f"Solar azimuth   : {dms(r['solar_azimuth'])}  ({r['solar_azimuth']:.4f})")
print(f"Solar altitude  : {dms(r['solar_altitude'])}  ({r['solar_altitude']:.4f})")
print(f"Grid bearing    : {dms(r['grid_bearing'])}  ({r['grid_bearing']:.4f})")
print(f"Grid convergence: {dms(r['grid_convergence'])}  ({r['grid_convergence']:.6f})")
print(f"True bearing    : {dms(r['true_bearing'])}")
print(f"Right tangent   : {dms(r['right_tangent'])}")
print(f"Left tangent    : {dms(r['left_tangent'])}")
