/*
 * eclipses.test.js: the N Body Ephemeris Engine against NASA's Five Millennium Canon of eclipses.
 *
 * For every solar and lunar eclipse from 1600 to 2400 (3,883 of them), the engine's own Sun, Earth
 * and Moon are searched for the instant of greatest eclipse: when the Moon's shadow axis passes
 * closest to Earth's center (solar), or the Moon passes closest to the axis of Earth's shadow
 * (lunar). That instant and that distance (gamma, in Earth radii) are compared with the canon.
 * Both are in Terrestrial Time, so the uncertainty in Earth's rotation (Delta T) plays no part.
 *
 *   node --test tests/eclipses.test.js          (about half a minute)
 *   node tests/eclipses.test.js --csv out.csv   (also writes every eclipse's differences)
 *
 * The limits below sit a little above what engine 0.9.0 achieves (Earth's J2 and the tidal
 * slowing of the Moon modeled, dopri5 at rtol 1e-13), so a change that makes the Moon worse fails.
 * Canon: Fred Espenak and Jean Meeus, NASA's GSFC. Fixture: tests/fixtures/eclipse-canon-1600-2400.json,
 * rows [kind "S"|"L", year, month, day, JD of greatest eclipse (TT), gamma].
 */
'use strict';
const path = require('path');
const fs = require('fs');
const NB = require(path.join(__dirname, '..', 'nbody.js'));
const CANON = require(path.join(__dirname, 'fixtures', 'eclipse-canon-1600-2400.json'));

const AU = NB.AU_KM, RE = 6378.137, C = 299792.458 / AU * 86400;   // light: AU per day
const EPS = 23.4392911 * Math.PI / 180, NORTH = [0, Math.sin(EPS), Math.cos(EPS)];   // celestial pole, ecliptic J2000
const RTOL = 1e-13;   // the same as the Solar System Atlas's worker (nbody-atlas.js)

const LIMITS = [
  // years, largest timing difference (s), median (s), largest gamma difference
  { from: 1980, to: 2030, maxDt: 180, medDt: 90, maxDg: 0.001 },
  { from: 1900, to: 2100, maxDt: 360, medDt: 220, maxDg: 0.002 },
  { from: 1600, to: 2400, maxDt: 1500, medDt: 350, maxDg: 0.15 },
];

const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const len = (a) => Math.sqrt(dot(a, a));

// Heliocentric Earth (center) and Moon at the system's current time, with their velocities
function bodies(sys, iS, iE, iM) {
  const p = (k) => [0, 1, 2].map((c) => sys.pos[3 * k + c] - sys.pos[3 * iS + c]);
  const v = (k) => [0, 1, 2].map((c) => sys.vel[3 * k + c] - sys.vel[3 * iS + c]);
  return { E: p(iE), M: p(iM), vE: v(iE), vM: v(iM) };
}
// Axis distance (Earth radii) and sign (+ north), light time from the Moon to Earth applied
function axis(kind, b) {
  const at = (p, v, dt) => p.map((x, i) => x + v[i] * dt);
  const lt = len(sub(b.M, b.E)) / C;
  if (kind === 'S') {
    const M = at(b.M, b.vM, -lt), u = M.map((x) => x / len(M)), perp = sub(b.E, u.map((x) => x * dot(b.E, u)));
    return { d: len(perp) * AU / RE, s: dot(perp, NORTH) > 0 ? -1 : 1 };
  }
  const E = at(b.E, b.vE, -lt), w = E.map((x) => x / len(E)), perp = sub(b.M, w.map((x) => x * dot(b.M, w)));
  return { d: len(perp) * AU / RE, s: dot(perp, NORTH) > 0 ? 1 : -1 };
}
// Least squares parabola through d^2 at 13 points, 10 minutes apart, centered on t0 (days)
function fitMinimum(samples) {
  let S = [0, 0, 0, 0, 0], T = [0, 0, 0];
  for (const [x, y] of samples) { for (let p = 0; p < 5; p++) S[p] += x ** p; for (let p = 0; p < 3; p++) T[p] += y * x ** p; }
  const A = [[S[0], S[1], S[2]], [S[1], S[2], S[3]], [S[2], S[3], S[4]]];
  const det = (m) => m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
  const col = (j) => A.map((row, i) => row.map((v, k) => (k === j ? T[i] : v)));
  const D = det(A), a0 = det(col(0)) / D, a1 = det(col(1)) / D, a2 = det(col(2)) / D, x = -a1 / (2 * a2);
  return { x, d2: a0 + a1 * x + a2 * x * x };
}

function run() {
  const base = NB.buildSolarSystem({ gr: true });
  const iS = base.index('sun'), iE = base.index('earth'), iM = base.index('moon');
  const results = [];
  for (const dir of [1, -1]) {   // out from J2000 both ways, as the atlas's worker does
    const list = CANON.filter((r) => (r[4] - NB.J2000) * dir >= 0).sort((a, b) => dir * (a[4] - b[4]));
    const sys = base.clone(), integ = NB.createIntegrator('dopri5', { rtol: RTOL, hMax: 1 });
    for (const r of list) {
      // coarse: the engine's own closest approach, which can sit tens of minutes from the canon's
      integ.advanceTo(sys, r[4] - 0.08);
      const probe = sys.clone(), fine = NB.createIntegrator('dopri5', { rtol: 1e-13, hMax: 0.005 });
      let best = 0, bd = Infinity;
      for (let k = 0; k <= 16; k++) { const t = -0.08 + k * 0.01; fine.advanceTo(probe, r[4] + t); const a = axis(r[0], bodies(probe, iS, iE, iM)); if (a.d < bd) { bd = a.d; best = t; } }
      // fine: 13 samples around it
      const s2 = sys.clone(), f2 = NB.createIntegrator('dopri5', { rtol: 1e-13, hMax: 0.005 }), samples = [];
      let sign = 1;
      for (let k = -6; k <= 6; k++) { const t = best + k / 144; f2.advanceTo(s2, r[4] + t); const a = axis(r[0], bodies(s2, iS, iE, iM)); samples.push([t - best, a.d * a.d]); if (k === 0) sign = a.s; }
      const m = fitMinimum(samples);
      results.push({ kind: r[0], year: r[1], month: r[2], day: r[3], dt: (best + m.x) * 86400, gamma: sign * Math.sqrt(Math.max(0, m.d2)), canon: r[5] });
    }
  }
  return results.sort((a, b) => a.year - b.year || a.month - b.month || a.day - b.day);
}

function summary(results, from, to) {
  const sel = results.filter((r) => r.year >= from && r.year <= to);
  const adt = sel.map((r) => Math.abs(r.dt)).sort((a, b) => a - b), adg = sel.map((r) => Math.abs(r.gamma - r.canon)).sort((a, b) => a - b);
  return { n: sel.length, medDt: adt[adt.length >> 1], maxDt: adt[adt.length - 1], p95: adt[Math.floor(adt.length * 0.95)], medDg: adg[adg.length >> 1], maxDg: adg[adg.length - 1] };
}

const results = run();
const csvAt = process.argv.indexOf('--csv');
if (csvAt > 0 && process.argv[csvAt + 1]) {
  fs.writeFileSync(process.argv[csvAt + 1], 'kind,year,month,day,dt_seconds,gamma_engine,gamma_canon\n' +
    results.map((r) => [r.kind, r.year, r.month, r.day, r.dt.toFixed(1), r.gamma.toFixed(5), r.canon].join(',')).join('\n') + '\n');
}
console.log(`Engine ${NB.VERSION} against NASA's Five Millennium Canon (engine minus canon, time of greatest eclipse)`);
for (const L of LIMITS) {
  const s = summary(results, L.from, L.to);
  console.log(`  ${L.from}-${L.to}: ${s.n} eclipses · median ${s.medDt.toFixed(0)} s · 95% ${s.p95.toFixed(0)} s · largest ${s.maxDt.toFixed(0)} s · gamma median ${s.medDg.toFixed(5)}, largest ${s.maxDg.toFixed(4)}`);
}

let test;
try { test = require('node:test'); } catch (e) { test = null; }
const assert = require('assert');
const checks = () => {
  for (const L of LIMITS) {
    const s = summary(results, L.from, L.to);
    assert.ok(s.n > 0, `no eclipses ${L.from}-${L.to}`);
    assert.ok(s.maxDt <= L.maxDt, `${L.from}-${L.to}: largest timing difference ${s.maxDt.toFixed(0)} s is over ${L.maxDt} s`);
    assert.ok(s.medDt <= L.medDt, `${L.from}-${L.to}: median timing difference ${s.medDt.toFixed(0)} s is over ${L.medDt} s`);
    assert.ok(s.maxDg <= L.maxDg, `${L.from}-${L.to}: largest gamma difference ${s.maxDg.toFixed(4)} is over ${L.maxDg}`);
  }
  // the tides: with them, the differences at the two ends of the range are about equal and opposite
  const early = results.filter((r) => r.year < 1650).map((r) => r.dt), late = results.filter((r) => r.year >= 2350).map((r) => r.dt);
  const mean = (a) => a.reduce((x, y) => x + y, 0) / a.length, even = (mean(early) + mean(late)) / 2;
  assert.ok(Math.abs(even) < 300, `the ends differ in the same direction by ${even.toFixed(0)} s on average: the Moon's tidal slowing looks wrong`);
  // J2: no steady drift around J2000
  const mid = results.filter((r) => r.year >= 1950 && r.year <= 2050), yr = (r) => r.year + (r.month - 0.5) / 12;
  const mx = mean(mid.map(yr)), my = mean(mid.map((r) => r.dt));
  const slope = mid.reduce((a, r) => a + (yr(r) - mx) * (r.dt - my), 0) / mid.reduce((a, r) => a + (yr(r) - mx) ** 2, 0);
  assert.ok(Math.abs(slope) < 6, `timing drifts ${slope.toFixed(1)} s per year around J2000: check Earth's J2 on the Moon`);
};
if (test) test('the engine reproduces NASA\'s eclipse canon from 1600 to 2400', checks);
else { checks(); console.log('All eclipse checks passed'); }
