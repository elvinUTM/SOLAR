(function (root) {
  'use strict';

  const D2R = Math.PI / 180;
  const R2D = 180 / Math.PI;

  const ELLIPSOIDS = {
    GDM2000: { a: 6378137.0, invf: 298.257222101, label: 'GDM2000 / GRS 1980 (Cassini)' },
    KERTAU:  { a: 6377304.063, invf: 300.8017,    label: 'Kertau 1948 / Everest Modified (legacy)' },
  };

  const STATE_EPSG = [
    { lat0: 2.0425561,   lon0: 103.561065917, code: 'EPSG:3377',  state: 'Johor' },
    { lat0: 2.712120508, lon0: 101.939702692, code: 'EPSG:3378',  state: 'Negeri Sembilan / Melaka' },
    { lat0: 3.710747953, lon0: 102.434613256, code: 'EPSG:3379',  state: 'Pahang' },
    { lat0: 3.680104939, lon0: 101.506801614, code: 'EPSG:3380',  state: 'Selangor' },
    { lat0: 4.945825511, lon0: 102.893612489, code: 'EPSG:3381?', state: 'Terengganu' },
    { lat0: 5.420890092, lon0: 100.344655622, code: 'EPSG:3382',  state: 'Pulau Pinang / Seberang Perai' },
    { lat0: 5.964672653, lon0: 100.636371833, code: 'EPSG:3383',  state: 'Kedah / Perlis' },
    { lat0: 4.859068022, lon0: 100.815408439, code: 'EPSG:3384?', state: 'Perak' },
    { lat0: 5.893633264, lon0: 102.175623692, code: 'EPSG:3385',  state: 'Kelantan' },
  ];

  function getEllipsoid(key) {
    const ell = (typeof key === 'string' ? ELLIPSOIDS[key] : key) || ELLIPSOIDS.GDM2000;
    const f = 1 / ell.invf;
    return { a: ell.a, invf: ell.invf, f, e2: 2 * f - f * f, label: ell.label };
  }

  function datumLabel(lat0, ellipsoidKey = 'GDM2000') {
    const ell = ELLIPSOIDS[ellipsoidKey] || ELLIPSOIDS.GDM2000;
    if (ell === ELLIPSOIDS.GDM2000) {
      const hit = STATE_EPSG.find((e) => Math.abs(e.lat0 - lat0) < 1e-6);
      if (hit) {
        const pend = hit.code.endsWith('?');
        const code = hit.code.replace('?', '');
        return 'GDM2000 / GRS 1980 · ' + hit.state + ' Grid (' + code + (pend ? ', UNCONFIRMED — verify' : '') + ')';
      }
      return 'GDM2000 / GRS 1980 (custom origin — set EPSG manually)';
    }
    return ell.label;
  }

  // ---------- angle & time helpers ----------
  function dmsStr(dd, pad = 3) {
    const s = dd < 0 ? '-' : '';
    dd = Math.abs(dd);
    let d = Math.floor(dd);
    let m = Math.floor((dd - d) * 60);
    let sec = Math.round(((dd - d) * 60 - m) * 60);
    if (sec === 60) { sec = 0; m++; }
    if (m === 60) { m = 0; d++; }
    return s + String(d).padStart(pad, '0') + '° ' + String(m).padStart(2, '0') + '′ ' + String(sec).padStart(2, '0') + '″';
  }

  function parseDmmss(v) {
    if (typeof v === 'string') {
      const s = v.trim();
      if (/[°'′"″\s]/.test(s)) {
        const m = s.match(/^([+-]?)\s*(\d+(?:\.\d+)?)\D+(\d+(?:\.\d+)?)(?:\D+(\d+(?:\.\d+)?))?/);
        if (m) {
          const sg = m[1] === '-' ? -1 : 1;
          return sg * (parseFloat(m[2]) + parseFloat(m[3]) / 60 + (m[4] ? parseFloat(m[4]) / 3600 : 0));
        }
      }
    }
    v = parseFloat(v);
    const s = Math.sign(v) || 1;
    v = Math.abs(v);
    const d = Math.floor(v);
    const r = Math.round((v - d) * 10000);
    return s * (d + Math.floor(r / 100) / 60 + (r % 100) / 3600);
  }

  function parseTime(v) {
    if (typeof v === 'string' && v.includes(':')) {
      const p = v.trim().split(':').map(Number);
      return p[0] + (p[1] || 0) / 60 + (p[2] || 0) / 3600;
    }
    return parseDmmss(v);
  }

  function formatTimeDmmss(h) {
    h = ((h % 24) + 24) % 24;
    let tot = Math.round(h * 3600) % 86400;
    const hh = Math.floor(tot / 3600);
    tot -= hh * 3600;
    const mm = Math.floor(tot / 60);
    const ss = tot - mm * 60;
    return String(hh) + '.' + String(mm).padStart(2, '0') + String(ss).padStart(2, '0');
  }

  function formatTimeColon(h) {
    let tot = Math.round(h * 3600);
    const hh = Math.floor(tot / 3600);
    tot -= hh * 3600;
    const mm = Math.floor(tot / 60);
    const ss = tot - mm * 60;
    return String(hh).padStart(2, '0') + ':' + String(mm).padStart(2, '0') + ':' + String(ss).padStart(2, '0');
  }

  function angleDiff(a, b) {
    return ((a - b + 180) % 360 + 360) % 360 - 180;
  }

  function meanAngle(arr) {
    const ref = arr[0];
    let sum = 0;
    for (const a of arr) sum += angleDiff(a, ref);
    return ((ref + sum / arr.length) % 360 + 360) % 360;
  }

  // ---------- Cassini-Soldner inverse (stateless) ----------
  function merid(phi, ell = getEllipsoid('GDM2000')) {
    const { a: A, e2: E2 } = ell;
    const e4 = E2 * E2, e6 = e4 * E2;
    return A * ((1 - E2 / 4 - 3 * e4 / 64 - 5 * e6 / 256) * phi
      - (3 * E2 / 8 + 3 * e4 / 32 + 45 * e6 / 1024) * Math.sin(2 * phi)
      + (15 * e4 / 256 + 45 * e6 / 1024) * Math.sin(4 * phi)
      - (35 * e6 / 3072) * Math.sin(6 * phi));
  }

  function invMerid(M, ell = getEllipsoid('GDM2000')) {
    const { a: A, e2: E2 } = ell;
    const mu = M / (A * (1 - E2 / 4 - 3 * E2 * E2 / 64 - 5 * (E2 ** 3) / 256));
    const e1 = (1 - Math.sqrt(1 - E2)) / (1 + Math.sqrt(1 - E2));
    return mu + (3 * e1 / 2 - 27 * (e1 ** 3) / 32) * Math.sin(2 * mu)
      + (21 * e1 * e1 / 16 - 55 * (e1 ** 4) / 32) * Math.sin(4 * mu)
      + (151 * (e1 ** 3) / 96) * Math.sin(6 * mu);
  }

  function cassiniInv(E, N, lat0, lon0, ellipsoidKey = 'GDM2000') {
    const ell = getEllipsoid(ellipsoidKey);
    const { a: A, e2: E2 } = ell;
    const M = merid(lat0 * D2R, ell) + N;
    const phi1 = invMerid(M, ell);
    const T1 = Math.tan(phi1) ** 2;
    const N1 = A / Math.sqrt(1 - E2 * (Math.sin(phi1) ** 2));
    const R1 = A * (1 - E2) / Math.pow(1 - E2 * (Math.sin(phi1) ** 2), 1.5);
    const D = E / N1;
    const phi = phi1 - Math.tan(phi1) * (N1 / R1) * (D * D / 2 - (1 + 3 * T1) * (D ** 4) / 24);
    const lam = D - T1 * (D ** 3) / 3 + (1 + 3 * T1) * T1 * (D ** 5) / 15;
    return [phi * R2D, lon0 + (lam / Math.cos(phi1)) * R2D];
  }

  function gridConvergence(E, latDeg, ellipsoidKey = 'GDM2000') {
    const { a: A } = getEllipsoid(ellipsoidKey);
    return (E / (A * Math.cos(latDeg * D2R))) * Math.sin(latDeg * D2R) * R2D;
  }

  // ---------- NOAA solar position & JUPEM atmospheric correction ----------
  function julianDay(y, m, d, hUT) {
    if (m <= 2) { y--; m += 12; }
    const Aa = Math.floor(y / 100);
    const B = 2 - Aa + Math.floor(Aa / 4);
    return Math.floor(365.25 * (y + 4716)) + Math.floor(30.6001 * (m + 1)) + d + B - 1524.5 + hUT / 24;
  }

  function jupemBiasan(altDeg, P = 1010, Tc = 30, Rau = 1) {
    const h = altDeg * D2R;
    const r = (52.5 / Math.tan(h)) * (P / 1010) * (303 / (273 + Tc));
    const p = (8.794 / Rau) * Math.cos(h);
    return (r - p) / 3600;
  }

  function sunPos(lat, lon, y, mo, d, hUT, P = 1010, Tc = 30) {
    const T = (julianDay(y, mo, d, hUT) - 2451545) / 36525;
    const L0 = (280.46646 + T * (36000.76983 + T * 3.032e-4)) % 360;
    const M = 357.52911 + T * (35999.05029 - 1.537e-4 * T);
    const e = 0.016708634 - T * (4.2037e-5 + 1.267e-7 * T);
    const Mr = M * D2R;
    const C = Math.sin(Mr) * (1.914602 - T * (0.004817 + 1.4e-5 * T))
      + Math.sin(2 * Mr) * (0.019993 - 1.01e-4 * T) + Math.sin(3 * Mr) * 2.89e-4;
    const trueLong = L0 + C, nu = M + C;
    const Rau = 1.000001018 * (1 - e * e) / (1 + e * Math.cos(nu * D2R));
    const omega = 125.04 - 1934.136 * T;
    const appLong = trueLong - 0.00569 - 0.00478 * Math.sin(omega * D2R);
    const eps0 = 23 + (26 + (21.448 - T * (46.815 + T * (5.9e-4 - T * 1.813e-3))) / 60) / 60;
    const eps = eps0 + 0.00256 * Math.cos(omega * D2R);
    const decl = Math.asin(Math.sin(eps * D2R) * Math.sin(appLong * D2R)) * R2D;
    const y2 = Math.tan(eps * D2R / 2) ** 2, L0r = L0 * D2R;
    const eot = 4 * R2D * (y2 * Math.sin(2 * L0r) - 2 * e * Math.sin(Mr)
      + 4 * e * y2 * Math.sin(Mr) * Math.cos(2 * L0r)
      - 0.5 * y2 * y2 * Math.sin(4 * L0r) - 1.25 * e * e * Math.sin(2 * Mr));
    const tst = ((hUT * 60 + eot + 4 * lon) % 1440 + 1440) % 1440;
    const ha = tst / 4 - 180;
    const latr = lat * D2R, dr = decl * D2R, har = ha * D2R;
    let cosz = Math.sin(latr) * Math.sin(dr) + Math.cos(latr) * Math.cos(dr) * Math.cos(har);
    cosz = Math.min(1, Math.max(-1, cosz));
    const zen = Math.acos(cosz) * R2D;
    let az;
    const den = Math.cos(latr) * Math.sin(zen * D2R);
    if (Math.abs(den) > 1e-3) {
      let c = (Math.sin(latr) * cosz - Math.sin(dr)) / den;
      c = Math.min(1, Math.max(-1, c));
      az = 180 - Math.acos(c) * R2D;
      if (ha > 0) az = -az;
      az = ((az % 360) + 360) % 360;
    } else {
      az = lat > 0 ? 180 : 0;
    }
    const elTrue = 90 - zen;
    const h1 = elTrue + jupemBiasan(Math.max(elTrue, 3), P, Tc, Rau);
    const elApp = elTrue + jupemBiasan(Math.max(h1, 3), P, Tc, Rau);
    const sd = 959.63 / Rau / 3600;
    return { az, alt: elApp, trueAlt: elTrue, zen: 90 - elApp, decl, sd, ha, Rau };
  }

  function altAzimuth(lat, dec, hAdj, isAfternoon = false) {
    const phi = lat * D2R, d = dec * D2R, h = hAdj * D2R;
    let c = (Math.sin(d) - Math.sin(phi) * Math.sin(h)) / (Math.cos(phi) * Math.cos(h));
    c = Math.min(1, Math.max(-1, c));
    const az = Math.acos(c) * R2D;
    return isAfternoon ? ((360 - az) % 360) : az;
  }

  function purataTR(openS, closeS) {
    const o = ((parseDmmss(openS) % 360) + 360) % 360;
    if (closeS === undefined || closeS === null || closeS === '') return o;
    const c = ((parseDmmss(closeS) % 360) + 360) % 360;
    const sameFace = Math.abs(angleDiff(c, o)) < 90;
    const cb = sameFace ? c : ((c - 180) % 360 + 360) % 360;
    return meanAngle([o, cb]);
  }

  // ---------- High-level pure workflows ----------
  function predictObservation(params) {
    const {
      stationE, stationN, lat0, lon0, utcOffset, date, startTime,
      backsightBearing, backsightE, backsightN,
      circleOnBacksight, intervalMin = 1,
      temperature = 30, pressure = null, elevation = 0,
      ellipsoid = 'GDM2000',
    } = params;

    const [Y, Mo, Dd] = date.split('-').map(Number);
    const h0 = typeof startTime === 'number' ? startTime : parseTime(startTime);
    const trSet = ((parseDmmss(circleOnBacksight) % 360) + 360) % 360;
    const [lat, lon] = cassiniInv(stationE, stationN, lat0, lon0, ellipsoid);

    let gridBS;
    if (backsightBearing !== undefined && backsightBearing !== null && backsightBearing !== '') {
      gridBS = ((parseDmmss(backsightBearing) % 360) + 360) % 360;
    } else if (backsightE !== undefined && backsightN !== undefined) {
      gridBS = ((Math.atan2(backsightE - stationE, backsightN - stationN) * R2D) % 360 + 360) % 360;
    } else {
      throw new Error('Provide backsightBearing or backsightE/backsightN.');
    }

    const gamma = gridConvergence(stationE, lat, ellipsoid);
    const P = (pressure === null || pressure === undefined || pressure === '')
      ? 1013.25 * Math.pow(1 - 2.25577e-5 * elevation, 5.25588)
      : Number(pressure);
    const Tc = Number(temperature);

    const seq = [
      { face: 'FL', limb: +1, tag: 'O+ right' },
      { face: 'FL', limb: -1, tag: '+O left' },
      { face: 'FR', limb: -1, tag: '+O left' },
      { face: 'FR', limb: +1, tag: 'O+ right' },
    ];

    const pointings = [];
    const azList = [];
    let decl = 0, sd = 0;

    seq.forEach((s, i) => {
      let hUT = h0 + i * intervalMin / 60 - utcOffset;
      let y = Y, mo = Mo, dd = Dd;
      if (hUT < 0) {
        hUT += 24;
        const dt = new Date(Date.UTC(Y, Mo - 1, Dd));
        dt.setUTCDate(dt.getUTCDate() - 1);
        y = dt.getUTCFullYear(); mo = dt.getUTCMonth() + 1; dd = dt.getUTCDate();
      }
      const p = sunPos(lat, lon, y, mo, dd, hUT, P, Tc);
      azList.push(p.az);
      decl = p.decl;
      sd = p.sd;
      const sunGrid = ((p.az - gamma) % 360 + 360) % 360;
      const centre = ((trSet + sunGrid - gridBS) % 360 + 360) % 360;
      const dH = s.limb * p.sd / Math.cos(p.alt * D2R);
      let hz = ((centre + dH) % 360 + 360) % 360;
      let vt = p.zen;
      if (s.face === 'FR') {
        hz = (hz + 180) % 360;
        vt = 360 - p.zen;
      }
      const lm = h0 + i * intervalMin / 60;
      pointings.push({
        face: s.face,
        limb: s.limb,
        tag: s.tag,
        localHour: lm,
        timeStr: formatTimeColon(lm),
        horizontal: hz,
        vertical: vt,
        azimuth: p.az,
        altitude: p.alt,
      });
    });

    const pa = sunPos(lat, lon, Y, Mo, Dd, h0 - utcOffset, P, Tc);
    const pb = sunPos(lat, lon, Y, Mo, Dd, h0 - utcOffset + 1 / 3600, P, Tc);
    const azRate = Math.abs(angleDiff(pb.az, pa.az) * 3600);

    return {
      lat, lon, decl, sd, gridBS, gamma, trSet,
      meanAzimuth: meanAngle(azList),
      azRate,
      datum: datumLabel(lat0, ellipsoid),
      pointings,
    };
  }

  function reduceSet(params) {
    const {
      name = 'SET 1',
      stationE, stationN, lat0, lon0, utcOffset, date,
      trOpen, trClose = '', declination = '',
      pointings,
      ellipsoid = 'GDM2000',
      almanakLookup = null,
    } = params;

    const [Y, Mo, Dd] = date.split('-').map(Number);
    const [lat, lon] = cassiniInv(stationE, stationN, lat0, lon0, ellipsoid);
    const gamma = gridConvergence(stationE, lat, ellipsoid);
    const tirusan = -gamma;

    const hzL = [], altL = [], tL = [], frL = [];
    for (const pt of pointings) {
      if (!pt || pt.time === '' || pt.horizontal === '' || pt.vertical === '') continue;
      const tt = typeof pt.time === 'number' ? pt.time : parseTime(pt.time);
      if (isNaN(tt)) throw new Error(`Invalid time "${pt.time}" in ${name}.`);
      tL.push(tt);
      const isFR = pt.face ? String(pt.face).toUpperCase() === 'FR' : Boolean(pt.isFR);
      frL.push(isFR);
      let hz = typeof pt.horizontal === 'number' ? pt.horizontal : parseDmmss(pt.horizontal);
      if (isNaN(hz)) throw new Error(`Invalid horizontal reading "${pt.horizontal}" in ${name}.`);
      hz = isFR ? ((hz - 180) % 360 + 360) % 360 : ((hz % 360) + 360) % 360;
      hzL.push(hz);
      const vt = typeof pt.vertical === 'number' ? pt.vertical : parseDmmss(pt.vertical);
      if (isNaN(vt)) throw new Error(`Invalid vertical reading "${pt.vertical}" in ${name}.`);
      const zen = isFR ? 360 - vt : vt;
      altL.push(90 - zen);
    }

    if (hzL.length === 0) return null;

    const meanT = tL.reduce((a, b) => a + b) / tL.length;
    const meanUT = meanT - utcOffset;
    const meanHz = meanAngle(hzL);
    const meanAlt = altL.reduce((a, b) => a + b) / altL.length;

    let dec, decSrc;
    if (declination !== '' && declination !== null && declination !== undefined) {
      dec = typeof declination === 'number' ? declination : parseDmmss(declination);
      decSrc = 'manual';
    } else {
      const ad = typeof almanakLookup === 'function' ? almanakLookup(Y, Mo, Dd, meanT) : null;
      if (ad !== null && ad !== undefined) {
        dec = ad;
        decSrc = (Y === 2026 ? 'Almanak 2026' : 'computed ' + Y);
      } else {
        dec = sunPos(lat, lon, Y, Mo, Dd, meanUT, 1010, 25).decl;
        decSrc = 'computed';
      }
    }

    const biasan = jupemBiasan(meanAlt, 1010, 30, 1);
    const altAdj = meanAlt - biasan;

    const e0 = sunPos(lat, lon, Y, Mo, Dd, meanUT, 1010, 30);
    const e1 = sunPos(lat, lon, Y, Mo, Dd, meanUT + 30 / 3600, 1010, 30);
    const az = altAzimuth(lat, dec, altAdj, e0.ha > 0);

    const altRate = (e1.alt - e0.alt) * 3600 / 30;
    const clockSec = altRate !== 0 ? ((meanAlt - e0.alt) * 3600) / altRate : 0;

    const flA = [], frA = [];
    for (let i = 0; i < altL.length; i++) {
      const adj = altL[i] - ((tL[i] - meanT) * 3600) * altRate / 3600;
      (frL[i] ? frA : flA).push(adj);
    }
    const idx = (flA.length && frA.length)
      ? (flA.reduce((a, b) => a + b) / flA.length - frA.reduce((a, b) => a + b) / frA.length) / 2
      : 0;

    const pTR = purataTR(trOpen, trClose);
    const trTrue = ((pTR + az - meanHz) % 360 + 360) % 360;
    const grid = ((trTrue + tirusan) % 360 + 360) % 360;

    return {
      name, lat, lon, tirusan,
      meanT, meanUT, meanHz, pTR, meanAlt, biasan, altAdj,
      dec, decSrc, az, trTrue, grid, clockSec, idx,
    };
  }

  function reduceSession(params) {
    const {
      stationE, stationN, lat0, lon0, utcOffset, date,
      sets, ellipsoid = 'GDM2000', almanakLookup = null,
    } = params;

    const rows = [];
    const grids = [];
    for (const s of sets) {
      const res = reduceSet({
        ...s,
        stationE, stationN, lat0, lon0, utcOffset, date,
        ellipsoid, almanakLookup,
      });
      if (res) {
        rows.push(res);
        grids.push(res.grid);
      }
    }
    if (grids.length === 0) throw new Error('Enter at least one complete set.');

    const meanGrid = meanAngle(grids);
    const spread = grids.length > 1 ? Math.abs(angleDiff(grids[0], grids[1])) * 3600 : 0;
    const worstClock = Math.max(...rows.map((r) => Math.abs(r.clockSec)));
    const worstIdx = Math.max(...rows.map((r) => Math.abs(r.idx))) * 60;

    return {
      datumLabel: getEllipsoid(ellipsoid).label,
      lat: rows[0].lat,
      lon: rows[0].lon,
      tirusan: rows[0].tirusan,
      rows,
      meanGrid,
      spread,
      worstClock,
      worstIdx,
    };
  }

  const api = {
    D2R, R2D,
    ELLIPSOIDS, STATE_EPSG,
    getEllipsoid, datumLabel,
    dmsStr, parseDmmss, parseTime, formatTimeDmmss, formatTimeColon,
    angleDiff, meanAngle,
    merid, invMerid, cassiniInv, gridConvergence,
    julianDay, jupemBiasan, sunPos, altAzimuth, purataTR,
    predictObservation, reduceSet, reduceSession,
  };

  if (typeof module !== 'undefined' && module.exports) {
    module.exports = api;
  }
  root.CerapanEngine = api;
})(typeof globalThis !== 'undefined' ? globalThis : window);
