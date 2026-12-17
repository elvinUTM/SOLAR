import json
import os
import unittest

import cerapan_complete as cc

FIXTURES_PATH = os.path.join(os.path.dirname(__file__), 'fixtures', 'sheets.json')
with open(FIXTURES_PATH, encoding='utf-8') as f:
    FIXTURES = json.load(f)


def dd_to_dmmss(dd):
    dd = dd % 360.0
    d = int(dd)
    m = int((dd - d) * 60)
    s = round(((dd - d) * 60 - m) * 60)
    if s == 60:
        s = 0
        m += 1
    if m == 60:
        m = 0
        d += 1
    if d == 360:
        d = 0
    return f'{d}.{m:02d}{s:02d}'


class TestCerapanHelpers(unittest.TestCase):
    def test_parse_time_formats(self):
        self.assertAlmostEqual(cc.parse_time('9.05'), 9 + 5 / 60, places=9)
        self.assertAlmostEqual(cc.parse_time('9.0530'), 9 + 5 / 60 + 30 / 3600, places=9)
        self.assertAlmostEqual(cc.parse_time('09:05:30'), 9 + 5 / 60 + 30 / 3600, places=9)

    def test_circular_mean_and_diff(self):
        self.assertAlmostEqual(cc.angle_diff(cc.mean_angle([0.25, 359.75, 359.75, 0.25]), 0.0), 0.0, places=6)
        self.assertAlmostEqual(cc.angle_diff(0.002778, 359.997222) * 3600, 20.0, places=1)

    def test_stateless_ellipsoid_parameter(self):
        lat_k, _ = cc.cassini_inverse(-55831.714, -21898.836, 2.0425561, 103.561065917, ellipsoid='KERTAU')
        lat_g, _ = cc.cassini_inverse(-55831.714, -21898.836, 2.0425561, 103.561065917, ellipsoid='GDM2000')
        lat_k2, _ = cc.cassini_inverse(-55831.714, -21898.836, 2.0425561, 103.561065917, ellipsoid='KERTAU')
        self.assertEqual(lat_k, lat_k2)
        self.assertNotEqual(lat_k, lat_g)


class TestSignedSheets(unittest.TestCase):
    def assertAngleClose(self, actual, expected_dmmss, tol_sec, msg=''):
        want = cc.parse_dmmss(expected_dmmss) if isinstance(expected_dmmss, str) else expected_dmmss
        diff_sec = abs(cc.angle_diff(actual, want)) * 3600
        self.assertLessEqual(
            diff_sec, tol_sec,
            f'{msg}: got {cc.dms(actual)}, want {cc.dms(want)} (diff={diff_sec:.2f}" > {tol_sec}")'
        )

    def test_all_signed_sheets(self):
        field_map = {
            'meanHz': 'purata_mengufuk',
            'pTR': 'purata_tr',
            'meanAlt': 'purata_altitud',
            'biasan': 'biasan_bezalihat',
            'altAdj': 'altitud_dilaras',
            'az': 'azimut',
            'trTrue': 'tanda_rujuk_sebenar',
            'grid': 'bearing_grid_tr',
        }
        for sheet in FIXTURES['signedSheets']:
            with self.subTest(sheet=sheet['id']):
                grids = []
                for s in sheet['sets']:
                    res = cc.reduce_set(
                        sheet['stationE'], sheet['stationN'],
                        sheet['state'], sheet['date'], sheet['utcOffset'],
                        s['trOpen'], s['pointings'],
                        circle_closing=s.get('trClose'),
                        declination=s.get('declination'),
                        ellipsoid='KERTAU',
                    )
                    grids.append(res['bearing_grid_tr'])
                    for k, v in s.get('expected', {}).items():
                        self.assertAngleClose(res[field_map[k]], v, sheet['tolSec'], f"{sheet['id']} {s['name']} {k}")
                mean_grid = cc.mean_angle(grids)
                self.assertAngleClose(mean_grid, sheet['expectedMeanGrid'], sheet['tolSec'], f"{sheet['id']} meanGrid")


class TestPredictReduceRoundTrip(unittest.TestCase):
    def test_round_trip_cases(self):
        for tc in FIXTURES['roundTripCases']:
            with self.subTest(case=tc['label']):
                preds = cc.predict(
                    tc['stationE'], tc['stationN'], tc['state'],
                    tc['date'], tc['startTime'].replace(':', '.')[:5],
                    utc_offset=8,
                    backsight_bearing=tc['backsight'],
                    circle_on_backsight=tc['trOpen'],
                )
                pts = [
                    {
                        'time': p['time'],
                        'face': p['face'],
                        'limb': p['limb'],
                        'horizontal': dd_to_dmmss(p['horizontal']),
                        'vertical': dd_to_dmmss(p['vertical']),
                    }
                    for p in preds
                ]
                red = cc.reduce_set(
                    tc['stationE'], tc['stationN'], tc['state'],
                    tc['date'], 8, tc['trOpen'], pts,
                )
                want = cc.parse_dmmss(tc['backsight'])
                diff_sec = abs(cc.angle_diff(red['bearing_grid_tr'], want)) * 3600
                self.assertLessEqual(
                    diff_sec, tc['tolSec'],
                    f"{tc['label']}: got {cc.dms(red['bearing_grid_tr'])}, want {cc.dms(want)} (diff={diff_sec:.2f}\")"
                )


if __name__ == '__main__':
    unittest.main()
