const { describe, it } = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');

const engine = require('../public/js/solar-engine.js');
const { almanakDec, ALMANAK } = require('../public/js/almanak.js');

const fixtures = JSON.parse(
  fs.readFileSync(path.join(__dirname, 'fixtures/sheets.json'), 'utf8')
);

function assertAngleClose(actual, expectedDmmss, tolSec, label) {
  const want = typeof expectedDmmss === 'number'
    ? expectedDmmss
    : engine.parseDmmss(expectedDmmss);
  const diffSec = Math.abs(engine.angleDiff(actual, want)) * 3600;
  assert.ok(
    diffSec <= tolSec,
    `${label}: got ${engine.dmsStr(actual)}, want ${engine.dmsStr(want)} (diff=${diffSec.toFixed(2)}" > ${tolSec}")`
  );
}

describe('Angle & time helpers', () => {
  it('parses d.mmss and DMS strings identically', () => {
    const expected = 66 + 44 / 60 + 6 / 3600;
    assert.ok(Math.abs(engine.parseDmmss('66.4406') - expected) < 1e-9);
    assert.ok(Math.abs(engine.parseDmmss('066° 44′ 06″') - expected) < 1e-9);
    assert.ok(Math.abs(engine.parseDmmss('66 44 06') - expected) < 1e-9);
    assert.ok(Math.abs(engine.parseDmmss('-13.4316') - -(13 + 43 / 60 + 16 / 3600)) < 1e-9);
  });

  it('parses both d.mmss and colon time strings without losing seconds', () => {
    assert.ok(Math.abs(engine.parseTime('9.05') - (9 + 5 / 60)) < 1e-9);
    assert.ok(Math.abs(engine.parseTime('9.0530') - (9 + 5 / 60 + 30 / 3600)) < 1e-9);
    assert.ok(Math.abs(engine.parseTime('09:05:30') - (9 + 5 / 60 + 30 / 3600)) < 1e-9);
  });

  it('formats negative UT times cleanly into 0..24h with seconds', () => {
    assert.equal(engine.formatTimeDmmss(-0.5), '23.3000');
    assert.equal(engine.formatTimeDmmss(8 + 43.5 / 60), '8.4330');
  });

  it('computes circular mean and shortest angular difference across 0°/360°', () => {
    assertAngleClose(engine.meanAngle([0.25, 359.75, 359.75, 0.25]), 0, 0.01, '4-pointing wrap');
    assertAngleClose(engine.meanAngle([359.997222, 0.002778]), 0, 0.01, '2-set wrap');
    assert.ok(Math.abs(engine.angleDiff(0.002778, 359.997222) * 3600 - 20) < 0.05);
  });

  it('handles both opposite-face and same-face TR closing across 0°/360°', () => {
    assertAngleClose(engine.purataTR('38.0000', '218.0010'), '38.0005', 0.1, 'opposite face');
    assertAngleClose(engine.purataTR('38.0000', '38.0010'), '38.0005', 0.1, 'same face');
    assertAngleClose(engine.purataTR('0.0000', '179.5950'), '359.5955', 0.1, 'wrap near 0');
  });
});

describe('Almanak & ephemeris', () => {
  it('contains 2024..2028 tables and matches NOAA declination within 15"', () => {
    for (const y of ['2024', '2025', '2026', '2027', '2028']) {
      assert.ok(ALMANAK[y], `missing year ${y}`);
    }
    const dec = almanakDec(2026, 10, 30, 8 + 43.5 / 60);
    const noaa = engine.sunPos(1.844, 103.05, 2026, 10, 30, 8 + 43.5 / 60 - 8).decl;
    assert.ok(Math.abs(dec - noaa) * 3600 < 15, `almanak vs NOAA diff too large`);
  });

  it('distinguishes morning (ha < 0) and afternoon (ha > 0) azimuths', () => {
    const am = engine.sunPos(3.31, 101.41, 2025, 6, 9, 9.1 - 8);
    const pm = engine.sunPos(3.31, 101.41, 2025, 6, 9, 16.0 - 8);
    assert.ok(am.ha < 0 && am.az < 180);
    assert.ok(pm.ha > 0 && pm.az > 180);

    const pmAzFromAlt = engine.altAzimuth(3.31, pm.decl, pm.trueAlt, true);
    assertAngleClose(pmAzFromAlt, pm.az, 1.0, 'PM altAzimuth matches sunPos.az');
  });

  it('is stateless across ellipsoid selections', () => {
    const [latG] = engine.cassiniInv(-55831.714, -21898.836, 2.0425561, 103.561065917, 'GDM2000');
    const [latK] = engine.cassiniInv(-55831.714, -21898.836, 2.0425561, 103.561065917, 'KERTAU');
    const [latG2] = engine.cassiniInv(-55831.714, -21898.836, 2.0425561, 103.561065917, 'GDM2000');
    assert.equal(latG, latG2);
    assert.notEqual(latG, latK);
  });
});

describe('Signed JUPEM booking sheets (regression)', () => {
  for (const sheet of fixtures.signedSheets) {
    it(`reproduces ${sheet.id} within ${sheet.tolSec}"`, () => {
      const res = engine.reduceSession({
        stationE: sheet.stationE,
        stationN: sheet.stationN,
        lat0: sheet.lat0,
        lon0: sheet.lon0,
        utcOffset: sheet.utcOffset,
        date: sheet.date,
        sets: sheet.sets,
        ellipsoid: 'GDM2000',
        almanakLookup: almanakDec,
      });

      if (sheet.expectedLat) {
        assertAngleClose(res.lat, sheet.expectedLat, 1.5, `${sheet.id} lat`);
      }
      if (sheet.expectedTirusan) {
        assertAngleClose(res.tirusan, sheet.expectedTirusan, 1.5, `${sheet.id} tirusan`);
      }
      assertAngleClose(res.meanGrid, sheet.expectedMeanGrid, sheet.tolSec, `${sheet.id} meanGrid`);

      sheet.sets.forEach((s, i) => {
        const got = res.rows[i];
        for (const [k, v] of Object.entries(s.expected || {})) {
          assertAngleClose(got[k], v, sheet.tolSec, `${sheet.id} ${s.name} ${k}`);
        }
      });
    });
  }
});

describe('Predict -> Reduce round-trip', () => {
  for (const tc of fixtures.roundTripCases) {
    it(tc.label, () => {
      const pred = engine.predictObservation({
        stationE: tc.stationE,
        stationN: tc.stationN,
        lat0: tc.lat0,
        lon0: tc.lon0,
        utcOffset: 8,
        date: tc.date,
        startTime: tc.startTime,
        backsightBearing: tc.backsight,
        circleOnBacksight: tc.trOpen,
      });

      const red = engine.reduceSet({
        stationE: tc.stationE,
        stationN: tc.stationN,
        lat0: tc.lat0,
        lon0: tc.lon0,
        utcOffset: 8,
        date: tc.date,
        trOpen: tc.trOpen,
        pointings: pred.pointings.map((p) => ({
          time: p.timeStr,
          face: p.face,
          horizontal: engine.dmsStr(p.horizontal),
          vertical: engine.dmsStr(p.vertical),
        })),
      });

      assertAngleClose(red.grid, tc.backsight, tc.tolSec, tc.label);
    });
  }
});
