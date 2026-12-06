/*
 * nbody.js  v1.0.0  (one engine for the N Body Lab, the Solar System Atlas and the Exoplanet Atlas: Earth's J2 and tides
 *   on the Moon, exoplanet systems with measured orientation and transit geometry, spacecraft, sky events,
 *   resonances, small bodies, launch windows)
 * N Body Ephemeris Engine. No dependencies. Works in the browser (window.NBody)
 * and in Node (require('./nbody.js')).
 *
 * Units throughout: distance in AU, time in days, GM in AU^3/day^2.
 * "Mass" inside the engine always means GM, so G never appears explicitly.
 * Frame: ecliptic J2000, origin at the system barycenter.
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) module.exports = factory();
  else root.NBody = factory();
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  const VERSION = '1.0.0';

  // ---------------------------------------------------------------- constants
  const K_GAUSS = 0.01720209895;              // Gaussian gravitational constant
  const GM_SUN = K_GAUSS * K_GAUSS;           // AU^3/day^2
  const GM_SUN_KM = 132712440041.279419;      // km^3/s^2 (DE440)
  const AU_KM = 149597870.7;
  const J2000 = 2451545.0;                    // JD of 2000 Jan 1.5 TDB
  const DEG = Math.PI / 180;
  const C_AU_DAY = 299792.458 * 86400 / AU_KM;   // speed of light, AU/day
  const TWO_PI = 2 * Math.PI;

  // Convert a GM in km^3/s^2 to AU^3/day^2 by ratio to the Sun, which keeps
  // everything consistent with the Gaussian constant.
  const gmFromKm = (gmKm) => GM_SUN * (gmKm / GM_SUN_KM);

  // ---------------------------------------------------------------- Kepler
  // Solve M = E - e sin E for E (elliptic orbits).
  function solveKepler(M, e) {
    M = ((M % TWO_PI) + TWO_PI) % TWO_PI;
    if (M > Math.PI) M -= TWO_PI;
    let E = e < 0.8 ? M : (M >= 0 ? Math.PI : -Math.PI);
    for (let i = 0; i < 50; i++) {
      const f = E - e * Math.sin(E) - M;
      const fp = 1 - e * Math.cos(E);
      const d = f / fp;
      E -= d;
      if (Math.abs(d) < 1e-15) break;
    }
    return E;
  }

  /**
   * Classical elements to a Cartesian state about a central body.
   * el: { a (AU), e, i (deg), node (deg), argPeri (deg), M (deg) }
   * Returns { r: [x,y,z], v: [vx,vy,vz] } in AU and AU/day.
   */
  function elementsToState(el, mu) {
    const { a, e } = el;
    const i = el.i * DEG, O = el.node * DEG, w = el.argPeri * DEG;
    const E = solveKepler(el.M * DEG, e);
    const cosE = Math.cos(E), sinE = Math.sin(E);
    const fac = Math.sqrt(1 - e * e);
    // Position and velocity in the orbital plane (x toward perihelion).
    const xp = a * (cosE - e), yp = a * fac * sinE;
    const n = Math.sqrt(mu / (a * a * a));
    const Edot = n / (1 - e * cosE);
    const vxp = -a * sinE * Edot, vyp = a * fac * cosE * Edot;
    // Rotate by argPeri, inclination, node.
    const cO = Math.cos(O), sO = Math.sin(O), ci = Math.cos(i), si = Math.sin(i);
    const cw = Math.cos(w), sw = Math.sin(w);
    const R11 = cO * cw - sO * sw * ci, R12 = -cO * sw - sO * cw * ci;
    const R21 = sO * cw + cO * sw * ci, R22 = -sO * sw + cO * cw * ci;
    const R31 = sw * si, R32 = cw * si;
    return {
      r: [R11 * xp + R12 * yp, R21 * xp + R22 * yp, R31 * xp + R32 * yp],
      v: [R11 * vxp + R12 * vyp, R21 * vxp + R22 * vyp, R31 * vxp + R32 * vyp],
    };
  }

  /** Advance elements by dt days of pure two-body motion (the "Kepler model"). */
  function propagateKepler(el, mu, dt) {
    const n = Math.sqrt(mu / (el.a * el.a * el.a)) / DEG; // deg/day
    return elementsToState(Object.assign({}, el, { M: el.M + n * dt }), mu);
  }

  /**
   * Cartesian state to osculating elements about a central body (elliptic).
   * Returns { a, e, i, node, argPeri, M, varpi } with angles in degrees.
   */
  function stateToElements(r, v, mu) {
    const [x, y, z] = r, [vx, vy, vz] = v;
    const R = Math.hypot(x, y, z), V2 = vx * vx + vy * vy + vz * vz;
    const hx = y * vz - z * vy, hy = z * vx - x * vz, hz = x * vy - y * vx;
    const h = Math.hypot(hx, hy, hz);
    const a = 1 / (2 / R - V2 / mu);
    const rv = x * vx + y * vy + z * vz;
    // eccentricity vector
    const ex = (V2 - mu / R) * x / mu - rv * vx / mu;
    const ey = (V2 - mu / R) * y / mu - rv * vy / mu;
    const ez = (V2 - mu / R) * z / mu - rv * vz / mu;
    const e = Math.hypot(ex, ey, ez);
    const i = Math.acos(Math.max(-1, Math.min(1, hz / h)));
    const nx = -hy, ny = hx, nmag = Math.hypot(nx, ny);
    const node = nmag > 1e-14 ? Math.atan2(ny, nx) : 0;
    // longitude of perihelion: well defined even for tiny inclinations
    let varpi;
    if (nmag > 1e-14) {
      const cw = (nx * ex + ny * ey) / (nmag * e);
      let w = Math.acos(Math.max(-1, Math.min(1, cw)));
      if (ez < 0) w = 2 * Math.PI - w;
      varpi = node + w;
    } else varpi = Math.atan2(ey, ex) * Math.sign(hz || 1);
    // mean anomaly from eccentric anomaly
    const cosE = (1 - R / a) / e, sinE = rv / (e * Math.sqrt(mu * a));
    const E = Math.atan2(sinE, cosE);
    const M = E - e * Math.sin(E);
    const wrap = (ang) => ((ang / DEG) % 360 + 360) % 360;
    return { a, e, i: i / DEG, node: wrap(node), argPeri: wrap(varpi - node), M: wrap(M), varpi: wrap(varpi) };
  }

  // ---------------------------------------------------------------- System
  /**
   * A set of point masses. Structure of arrays in Float64 for speed.
   * bodies: [{ id, name, gm, r:[3], v:[3], color, radiusKm, type }]
   */
  class System {
    constructor(bodies, t0) {
      this.n = bodies.length;
      this.meta = bodies.map((b) => ({
        id: b.id, name: b.name || b.id, type: b.type || 'planet',
        color: b.color || '#ccc', radiusKm: b.radiusKm || 0,
        elements: b.elements || null, // initial osculating elements about the parent, if known
        parent: b.parent || 0,        // index of the body this one orbits (the star unless a moon)
      }));
      this.gm = new Float64Array(this.n);
      this.pos = new Float64Array(3 * this.n);
      this.vel = new Float64Array(3 * this.n);
      this.acc = new Float64Array(3 * this.n);
      this.accFresh = false;
      bodies.forEach((b, k) => {
        this.gm[k] = b.gm;
        for (let c = 0; c < 3; c++) { this.pos[3 * k + c] = b.r[c]; this.vel[3 * k + c] = b.v[c]; }
      });
      this.t0 = t0;
      this.t = t0;
      this.gr = false;      // add the Sun's post Newtonian (relativity) term
      this.j2 = null;       // { iE, iM, J2, R }: Earth's oblateness acting on the Moon (see addOblateness)
      this.tide = null;     // { iE, iM, ndot }: the tides' slow push on the Moon (see addTides)
      this.nStars = 1;      // bodies 0 .. nStars-1 are stars (two for a circumbinary system); the rest orbit their center of mass
      this.steps = 0;
      this.evals = 0;
    }

    index(id) { return this.meta.findIndex((m) => m.id === id); }

    clone() {
      const s = Object.create(System.prototype);
      Object.assign(s, this);
      s.meta = this.meta;
      s.gm = this.gm.slice(); s.pos = this.pos.slice(); s._vp = null;
      s.vel = this.vel.slice(); s.acc = this.acc.slice();
      return s;
    }

    /** Shift so the barycenter sits at the origin with zero momentum. */
    toBarycentric() {
      let M = 0; const R = [0, 0, 0], V = [0, 0, 0];
      for (let k = 0; k < this.n; k++) {
        M += this.gm[k];
        for (let c = 0; c < 3; c++) { R[c] += this.gm[k] * this.pos[3 * k + c]; V[c] += this.gm[k] * this.vel[3 * k + c]; }
      }
      for (let k = 0; k < this.n; k++)
        for (let c = 0; c < 3; c++) { this.pos[3 * k + c] -= R[c] / M; this.vel[3 * k + c] -= V[c] / M; }
      this.accFresh = false; this.dpValid = false;
      return this;
    }

    /**
     * Pairwise Newtonian gravity, direct summation, O(n^2).
     * With this.gr set, adds the 1PN relativistic term from the central star
     * (body 0), which needs velocities, so `vel` defaults to this.vel.
     */
    computeAcc(pos, out, vel) {
      const n = this.n, gm = this.gm;
      out.fill(0);
      for (let i = 0; i < n; i++) {
        const xi = pos[3 * i], yi = pos[3 * i + 1], zi = pos[3 * i + 2];
        for (let j = i + 1; j < n; j++) {
          const dx = pos[3 * j] - xi, dy = pos[3 * j + 1] - yi, dz = pos[3 * j + 2] - zi;
          const r2 = dx * dx + dy * dy + dz * dz;
          const inv3 = 1 / (r2 * Math.sqrt(r2));
          const fi = gm[j] * inv3, fj = gm[i] * inv3;
          out[3 * i] += fi * dx; out[3 * i + 1] += fi * dy; out[3 * i + 2] += fi * dz;
          out[3 * j] -= fj * dx; out[3 * j + 1] -= fj * dy; out[3 * j + 2] -= fj * dz;
        }
      }
      if (this.gr) this.addRelativity(pos, vel || this.vel, out);
      if (this.j2) this.addOblateness(pos, out);
      if (this.tide) this.addTides(pos, vel || this.vel, out);
      this.evals++;
    }

    /**
     * The tides the Moon raises on Earth run ahead of it (Earth turns faster than the Moon goes
     * round) and pull it forward: it spirals out about 3.8 cm a year and its mean motion slows,
     * by ndot (radians/day^2; about -25.86 arcseconds per century squared, the value NASA's eclipse
     * canons use). Modeled as a small push along the Moon's motion relative to Earth: for a near
     * circular orbit a push a_t changes the mean motion at dn/dt = -3 a_t / a, so a_t = -a ndot / 3.
     * Earth feels the opposite push (its rotation slows; that part, the length of day, is not modeled).
     */
    addTides(pos, vel, out) {
      const { iE, iM, ndot } = this.tide, gm = this.gm;
      const rx = pos[3 * iM] - pos[3 * iE], ry = pos[3 * iM + 1] - pos[3 * iE + 1], rz = pos[3 * iM + 2] - pos[3 * iE + 2];
      const vx = vel[3 * iM] - vel[3 * iE], vy = vel[3 * iM + 1] - vel[3 * iE + 1], vz = vel[3 * iM + 2] - vel[3 * iE + 2];
      const r = Math.sqrt(rx * rx + ry * ry + rz * rz), v = Math.sqrt(vx * vx + vy * vy + vz * vz);
      if (!v) return;
      const at = -r * ndot / 3, ax = at * vx / v, ay = at * vy / v, az = at * vz / v;
      out[3 * iM] += ax; out[3 * iM + 1] += ay; out[3 * iM + 2] += az;
      const q = gm[iM] / gm[iE];
      out[3 * iE] -= q * ax; out[3 * iE + 1] -= q * ay; out[3 * iE + 2] -= q * az;
    }

    /**
     * Earth's equatorial bulge (J2) acting on the Moon, and the equal and opposite pull on Earth.
     * Without it the Moon's mean motion comes out about 10 arcseconds a year too slow, which shifts
     * eclipse times by about 20 seconds a year away from J2000 (found by checking the engine
     * against NASA's Five Millennium Canon of eclipses). Earth's pole precesses around the
     * ecliptic pole once in about 25,800 years; its mean direction is used at the current time.
     */
    addOblateness(pos, out) {
      const { iE, iM, J2, R } = this.j2, gm = this.gm;
      const T = (this.t - J2000) / 36525;
      const eps = (23.4392911 - 0.0130042 * T) * DEG, lp = (90 - 1.396971 * T) * DEG;   // obliquity, pole longitude
      const px = Math.sin(eps) * Math.cos(lp), py = Math.sin(eps) * Math.sin(lp), pz = Math.cos(eps);
      const rx = pos[3 * iM] - pos[3 * iE], ry = pos[3 * iM + 1] - pos[3 * iE + 1], rz = pos[3 * iM + 2] - pos[3 * iE + 2];
      const r2 = rx * rx + ry * ry + rz * rz, r = Math.sqrt(r2), z = rx * px + ry * py + rz * pz;
      const k = 1.5 * J2 * gm[iE] * R * R / (r2 * r2 * r), f = 5 * z * z / r2 - 1;
      const ax = k * (f * rx - 2 * z * px), ay = k * (f * ry - 2 * z * py), az = k * (f * rz - 2 * z * pz);
      out[3 * iM] += ax; out[3 * iM + 1] += ay; out[3 * iM + 2] += az;
      const q = gm[iM] / gm[iE];
      out[3 * iE] -= q * ax; out[3 * iE + 1] -= q * ay; out[3 * iE + 2] -= q * az;
    }

    /**
     * Schwarzschild 1PN acceleration of each body from the star, in harmonic
     * coordinates (test particle form):
     *   a = GM/(c^2 r^3) [ (4 GM/r - v^2) r + 4 (r.v) v ]
     * using position and velocity relative to the star. The star gets the
     * mass weighted reaction so total momentum is still conserved. This is the
     * term responsible for Mercury's extra 43 arcseconds per century.
     */
    addRelativity(pos, vel, out) {
      const gs = this.gm[0], c2 = C_AU_DAY * C_AU_DAY;
      for (let k = 1; k < this.n; k++) {
        const x = pos[3 * k] - pos[0], y = pos[3 * k + 1] - pos[1], z = pos[3 * k + 2] - pos[2];
        const vx = vel[3 * k] - vel[0], vy = vel[3 * k + 1] - vel[1], vz = vel[3 * k + 2] - vel[2];
        const r2 = x * x + y * y + z * z, r = Math.sqrt(r2);
        const v2 = vx * vx + vy * vy + vz * vz, rv = x * vx + y * vy + z * vz;
        const f = gs / (c2 * r2 * r), A = 4 * gs / r - v2, B = 4 * rv;
        const ax = f * (A * x + B * vx), ay = f * (A * y + B * vy), az = f * (A * z + B * vz);
        out[3 * k] += ax; out[3 * k + 1] += ay; out[3 * k + 2] += az;
        const w = this.gm[k] / gs;
        out[0] -= w * ax; out[1] -= w * ay; out[2] -= w * az;
      }
    }

    /** Total energy (times G, since masses are GM). */
    energy() {
      const n = this.n, gm = this.gm, p = this.pos, v = this.vel;
      let T = 0, U = 0;
      for (let i = 0; i < n; i++) {
        T += 0.5 * gm[i] * (v[3 * i] ** 2 + v[3 * i + 1] ** 2 + v[3 * i + 2] ** 2);
        for (let j = i + 1; j < n; j++) {
          const dx = p[3 * j] - p[3 * i], dy = p[3 * j + 1] - p[3 * i + 1], dz = p[3 * j + 2] - p[3 * i + 2];
          U -= gm[i] * gm[j] / Math.sqrt(dx * dx + dy * dy + dz * dz);
        }
      }
      return T + U;
    }

    /** Total angular momentum vector. */
    angularMomentum() {
      const L = [0, 0, 0], p = this.pos, v = this.vel;
      for (let k = 0; k < this.n; k++) {
        const m = this.gm[k], x = p[3 * k], y = p[3 * k + 1], z = p[3 * k + 2];
        const vx = v[3 * k], vy = v[3 * k + 1], vz = v[3 * k + 2];
        L[0] += m * (y * vz - z * vy); L[1] += m * (z * vx - x * vz); L[2] += m * (x * vy - y * vx);
      }
      return L;
    }

    /** Position of body k relative to body `center` (default 0, the star). */
    relPos(k, center = 0) {
      return [0, 1, 2].map((c) => this.pos[3 * k + c] - this.pos[3 * center + c]);
    }

    /** Body k's position and velocity relative to what its planets orbit: the star, or for a circumbinary
     *  system the two stars' center of mass. { r: [x,y,z], v: [vx,vy,vz] } */
    relCentral(k) {
      const ns = this.nStars || 1;
      if (ns === 1) return { r: this.relPos(k, 0), v: [0, 1, 2].map((c) => this.vel[3 * k + c] - this.vel[c]) };
      let M = 0; const R = [0, 0, 0], V = [0, 0, 0];
      for (let j = 0; j < ns; j++) { M += this.gm[j]; for (let c = 0; c < 3; c++) { R[c] += this.gm[j] * this.pos[3 * j + c]; V[c] += this.gm[j] * this.vel[3 * j + c]; } }
      return { r: [0, 1, 2].map((c) => this.pos[3 * k + c] - R[c] / M), v: [0, 1, 2].map((c) => this.vel[3 * k + c] - V[c] / M) };
    }
    /** The stars' combined GM (what the planets orbit). */
    gmStars() { let g = 0; for (let j = 0; j < (this.nStars || 1); j++) g += this.gm[j]; return g; }
  }

  // ---------------------------------------------------------------- integrators
  // Every integrator exposes:
  //   advanceTo(sys, tTarget)  move sys toward tTarget (either direction)
  //   kind, label, symplectic, adaptive, forceEvalsPerStep
  // Fixed step integrators take whole steps of `dt` and never overshoot, so the
  // leftover carries to the next call. Splitting a step would break the
  // long term energy behavior of the symplectic methods.

  function fixedStepper(kind, label, symplectic, evalsPerStep, stepFn) {
    return function (opts) {
      const integ = {
        kind, label, symplectic, adaptive: false, forceEvalsPerStep: evalsPerStep,
        dt: opts.dt, lastStep: opts.dt,
        advanceTo(sys, tTarget) {
          const dir = tTarget >= sys.t ? 1 : -1;
          const h = dir * Math.abs(integ.dt);
          // Count whole steps up front (with a small tolerance) and set time by
          // multiplication, so rounding never silently drops a step.
          const nSteps = Math.floor(dir * (tTarget - sys.t) / Math.abs(h) + 1e-6);
          const tStart = sys.t;
          for (let s = 1; s <= nSteps; s++) {
            stepFn(sys, h, integ);
            sys.t = tStart + s * h; sys.steps++;
          }
          integ.lastStep = h;
        },
      };
      return integ;
    };
  }

  // Classic 4th order Runge Kutta. Accurate per step, but not symplectic:
  // energy error grows steadily over long runs.
  function rk4Step(sys, h, integ) {
    const n3 = 3 * sys.n;
    if (!integ._w || integ._w.n3 !== n3) {
      integ._w = { n3, x0: new Float64Array(n3), v0: new Float64Array(n3), xt: new Float64Array(n3),
        a: [0, 1, 2, 3].map(() => new Float64Array(n3)), v: [0, 1, 2, 3].map(() => new Float64Array(n3)) };
    }
    const W = integ._w, x = sys.pos, v = sys.vel;
    W.x0.set(x); W.v0.set(v);
    // k1
    W.v[0].set(W.v0); sys.computeAcc(W.x0, W.a[0], W.v[0]);
    // k2, k3, k4
    const fr = [0.5, 0.5, 1];
    for (let s = 1; s < 4; s++) {
      const f = fr[s - 1] * h;
      for (let q = 0; q < n3; q++) { W.xt[q] = W.x0[q] + f * W.v[s - 1][q]; W.v[s][q] = W.v0[q] + f * W.a[s - 1][q]; }
      sys.computeAcc(W.xt, W.a[s], W.v[s]);
    }
    const h6 = h / 6;
    for (let q = 0; q < n3; q++) {
      x[q] = W.x0[q] + h6 * (W.v[0][q] + 2 * W.v[1][q] + 2 * W.v[2][q] + W.v[3][q]);
      v[q] = W.v0[q] + h6 * (W.a[0][q] + 2 * W.a[1][q] + 2 * W.a[2][q] + W.a[3][q]);
    }
    sys.accFresh = false; sys.dpValid = false;
  }

  // Kick drift kick leapfrog. 2nd order, symplectic, time reversible.
  // Reuses the acceleration from the end of the previous step.
  // With relativity on, the force depends on velocity, which leapfrog does not
  // natively handle. After the drift we only know the half kicked velocity, and
  // using it biases the orbital speed at first order in the step (Mercury drifts
  // hundreds of thousands of km per century). Instead we predict the end of
  // step velocity from the Newtonian force alone and evaluate the relativistic
  // term with that. The relativistic term is 1e-8 of gravity, so the remaining
  // error is negligible.
  function kdk(sys, h) {
    const n3 = 3 * sys.n, x = sys.pos, v = sys.vel, a = sys.acc;
    if (!sys.accFresh) { sys.computeAcc(x, a); sys.accFresh = true; }
    const hh = 0.5 * h;
    for (let q = 0; q < n3; q++) { v[q] += hh * a[q]; x[q] += h * v[q]; }
    if (sys.gr) {
      sys.gr = false; sys.computeAcc(x, a); sys.gr = true;
      if (!sys._vp || sys._vp.length !== n3) sys._vp = new Float64Array(n3);
      const vp = sys._vp;
      for (let q = 0; q < n3; q++) vp[q] = v[q] + hh * a[q];
      sys.addRelativity(x, vp, a);
    } else sys.computeAcc(x, a);
    for (let q = 0; q < n3; q++) v[q] += hh * a[q];
    sys.dpValid = false;
  }
  function leapfrogStep(sys, h) { kdk(sys, h); }

  // Yoshida (1990) 4th order: three leapfrog substeps with weights w1, w0, w1.
  const Y_CBRT2 = Math.cbrt(2);
  const Y_W1 = 1 / (2 - Y_CBRT2), Y_W0 = -Y_CBRT2 / (2 - Y_CBRT2);
  function yoshidaStep(sys, h) { kdk(sys, Y_W1 * h); kdk(sys, Y_W0 * h); kdk(sys, Y_W1 * h); }

  // Dormand Prince 5(4) with adaptive step size control and FSAL.
  const DP = {
    c: [0, 1 / 5, 3 / 10, 4 / 5, 8 / 9, 1, 1],
    a: [
      [],
      [1 / 5],
      [3 / 40, 9 / 40],
      [44 / 45, -56 / 15, 32 / 9],
      [19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729],
      [9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656],
      [35 / 384, 0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84],
    ],
    b: [35 / 384, 0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84, 0],
    bs: [5179 / 57600, 0, 7571 / 16695, 393 / 640, -92097 / 339200, 187 / 2100, 1 / 40],
  };
  DP.e = DP.b.map((b, i) => b - DP.bs[i]);

  function dopri5(opts) {
    const integ = {
      kind: 'dopri5', label: 'Dormand Prince 5(4)', symplectic: false, adaptive: true,
      forceEvalsPerStep: 6, rtol: opts.rtol ?? 1e-10, atol: opts.atol ?? 1e-14,
      h: opts.dt ?? 1, hMax: opts.hMax ?? 50, lastStep: 0, rejected: 0,
      advanceTo(sys, tTarget) {
        const N = 6 * sys.n, n3 = 3 * sys.n;
        if (!integ._w || integ._w.N !== N) {
          integ._w = { N, y: new Float64Array(N), yt: new Float64Array(N), yn: new Float64Array(N),
            k: [0, 1, 2, 3, 4, 5, 6].map(() => new Float64Array(N)), fsal: false };
        }
        const W = integ._w, k = W.k;
        const f = (y, out) => {               // dy/dt = (v, a)
          for (let q = 0; q < n3; q++) out[q] = y[n3 + q];
          sys.computeAcc(y.subarray(0, n3), out.subarray(n3), y.subarray(n3));
        };
        const load = () => { W.y.set(sys.pos, 0); W.y.set(sys.vel, n3); };
        load();
        if (!W.fsal || W.sys !== sys || W.tFsal !== sys.t || !sys.dpValid) { f(W.y, k[0]); }
        const dir = tTarget >= sys.t ? 1 : -1;
        let guard = 0;
        while (dir * (tTarget - sys.t) > 1e-12 && guard++ < 1e6) {
          let h = Math.min(Math.abs(integ.h), integ.hMax, Math.abs(tTarget - sys.t)) * dir;
          for (let s = 1; s < 7; s++) {
            const row = DP.a[s];
            for (let q = 0; q < N; q++) {
              let acc = 0; for (let j = 0; j < s; j++) acc += row[j] * k[j][q];
              W.yt[q] = W.y[q] + h * acc;
            }
            f(W.yt, k[s]);
          }
          // 5th order solution is the last stage input (FSAL): yt already equals it.
          let err = 0;
          for (let q = 0; q < N; q++) {
            let e = 0; for (let j = 0; j < 7; j++) e += DP.e[j] * k[j][q];
            const sc = integ.atol + integ.rtol * Math.max(Math.abs(W.y[q]), Math.abs(W.yt[q]));
            const r = Math.abs(h * e) / sc; if (r > err) err = r;
          }
          const fac = err === 0 ? 5 : Math.min(5, Math.max(0.2, 0.9 * Math.pow(err, -0.2)));
          if (err <= 1) {
            W.y.set(W.yt); k[0].set(k[6]);
            sys.t += h; sys.steps++; integ.lastStep = h;
            // Only grow the stored step if we were not clamped by the target.
            if (Math.abs(h) >= Math.abs(integ.h) * 0.999 || fac < 1) integ.h = Math.abs(h) * fac;
          } else {
            integ.h = Math.abs(h) * fac; integ.rejected++;
          }
        }
        sys.pos.set(W.y.subarray(0, n3)); sys.vel.set(W.y.subarray(n3));
        sys.accFresh = false;
        W.fsal = true; W.tFsal = sys.t; W.sys = sys; sys.dpValid = true;
      },
    };
    return integ;
  }

  const INTEGRATORS = {
    rk4: { label: 'Runge Kutta 4', make: fixedStepper('rk4', 'Runge Kutta 4', false, 4, rk4Step) },
    leapfrog: { label: 'Leapfrog (KDK)', make: fixedStepper('leapfrog', 'Leapfrog (KDK)', true, 1, leapfrogStep) },
    yoshida4: { label: 'Yoshida 4', make: fixedStepper('yoshida4', 'Yoshida 4', true, 3, yoshidaStep) },
    dopri5: { label: 'Dormand Prince 5(4)', make: dopri5 },
  };
  function createIntegrator(kind, opts = {}) {
    if (!INTEGRATORS[kind]) throw new Error('Unknown integrator: ' + kind);
    return INTEGRATORS[kind].make(opts);
  }

  // ---------------------------------------------------------------- diagnostics
  /**
   * Records relative energy and angular momentum error over time.
   * Keeps at most `cap` samples by halving resolution when full, so a
   * 10,000 year run uses the same memory as a 10 year run.
   */
  class Diagnostics {
    constructor(sys, { cap = 1200, every = 1 } = {}) {
      this.E0 = sys.energy();
      const L = sys.angularMomentum(); this.L0 = L; this.L0mag = Math.hypot(...L);
      this.cap = cap; this.every = every;
      this.t = []; this.dE = []; this.dL = [];
      this.sample(sys, true);
    }
    measure(sys) {
      const dE = Math.abs((sys.energy() - this.E0) / this.E0);
      const L = sys.angularMomentum();
      const dL = Math.hypot(L[0] - this.L0[0], L[1] - this.L0[1], L[2] - this.L0[2]) / this.L0mag;
      return { dE, dL };
    }
    /** Record a sample if at least `every` days have passed since the last one (either direction). */
    sample(sys, force = false) {
      if (!force && this.t.length && Math.abs(sys.t - this.t[this.t.length - 1]) < this.every) return null;
      const m = this.measure(sys);
      this.t.push(sys.t); this.dE.push(m.dE); this.dL.push(m.dL);
      if (this.t.length > this.cap) {
        const keep = (_, i) => i % 2 === 0;
        this.t = this.t.filter(keep); this.dE = this.dE.filter(keep); this.dL = this.dL.filter(keep);
        this.every *= 2;
      }
      return m;
    }
  }

  // ---------------------------------------------------------------- presets
  // JPL approximate Keplerian elements (Standish), ecliptic J2000, epoch J2000.
  // These are mean elements, good to arcminutes near 2000. Step 2 replaces
  // them with Horizons state vectors.
  // [a AU, e, i deg, mean longitude L deg, longitude of perihelion deg, node deg]
  const PLANET_ELEMENTS = {
    mercury: [0.38709927, 0.20563593, 7.00497902, 252.25032350, 77.45779628, 48.33076593],
    venus:   [0.72333566, 0.00677672, 3.39467605, 181.97909950, 131.60246718, 76.67984255],
    earth:   [1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0.0],
    mars:    [1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891],
    jupiter: [5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909],
    saturn:  [9.53667594, 0.05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448],
    uranus:  [19.18916464, 0.04725744, 0.77263783, 313.23810451, 170.95427630, 74.01692503],
    neptune: [30.06992276, 0.00859048, 1.77004347, -55.12002969, 44.96476227, 131.78422574],
    pluto:   [39.48211675, 0.24882730, 17.14001206, 238.92903833, 224.06891629, 110.30393684],
  };
  // GM in km^3/s^2 (DE440). Planet values are system values (planet + moons);
  // "earth" is the Earth Moon barycenter, matching the elements above.
  const PLANET_GM_KM = {
    mercury: 22031.868551, venus: 324858.592, earth: 403503.235625, mars: 42828.375816,
    jupiter: 126712764.1, saturn: 37940584.8418, uranus: 5794556.4, neptune: 6836527.10058,
    pluto: 975.5,
  };
  const PLANET_STYLE = {
    mercury: ['Mercury', '#a8a29a', 2440], venus: ['Venus', '#e3c27a', 6052],
    earth: ['Earth Moon', '#5aa9e6', 6371], moon: ['Moon', '#c9c6bd', 1737], mars: ['Mars', '#d4643a', 3390],
    jupiter: ['Jupiter', '#d9a46c', 69911], saturn: ['Saturn', '#e6d08a', 58232],
    uranus: ['Uranus', '#8fd3d9', 25362], neptune: ['Neptune', '#5b7bea', 24622],
    pluto: ['Pluto', '#b89c86', 1188],
  };

  // JPL DE421 barycentric state vectors at J2000 (1 Jan 2000 12:00 TDB),
  // with Earth and the Moon as separate bodies (a single Earth Moon point
  // mass misses the Sun's tidal pull across the pair and drifts ~12,000 km
  // per century),
  // ecliptic J2000 frame, AU and AU/day, with DE421's own GM values.
  // Generated by tools/build_reference.py. These are exact snapshots, unlike
  // the mean elements above, so integrations started here track JPL closely.
  const DE421_J2000 = {
    sun: { gm: 0.0002959122082855911, r: [-0.007136456395244341, -0.0027957226471500914, 0.00020613670845251187], v: [5.378458816469042e-06, -7.4069127561074015e-06, -9.433276344107474e-08] },
    mercury: { gm: 4.91254957186794e-11, r: [-0.13723006244532032, -0.45008333929774585, -0.024392185751089875], v: [0.021371774104503666, -0.0064553965768456905, -0.0024879583753499093] },
    venus: { gm: 7.243452332698441e-10, r: [-0.7254387528105534, -0.03545003061682978, 0.04122031765221203], v: [0.0008034959684892898, -0.020302625615499746, -0.0003235458448675698] },
    earth: { gm: 8.887692462968594e-10, r: [-0.18427155535118353, 0.9644459641885519, 0.00020205102920507455], v: [-0.017202246610749716, -0.003166189051600883, 1.0633557681665392e-08] },
    moon: { gm: 1.0931894529945452e-11, r: [-0.18622083700837472, 0.9626078381544635, 0.00044450900165541647], v: [-0.016830576134679233, -0.0035883676297376868, -6.634904960946585e-06] },
    mars: { gm: 9.54954869562239e-11, r: [1.3835794654229197, -0.016212041227755707, -0.03426152409624831], v: [0.0006768779840434078, 0.0151798411782382, 0.0003015574289699221] },
    jupiter: { gm: 2.82534584085505e-07, r: [3.994040712133264, 2.935780358927591, -0.10157954508650084], v: [-0.004562935035030462, 0.006435799125073952, 7.548489962198747e-05] },
    saturn: { gm: 8.459706073308477e-08, r: [6.3992724071771425, 6.5671938900003575, -0.3688703280502696], v: [-0.004286973413521458, 0.003882908787828494, 0.00010285350680773934] },
    uranus: { gm: 1.29202482579265e-08, r: [14.424720796003834, -13.737116271385357, -0.2379330703166993], v: [0.0026834835172542646, 0.002665289176079477, -2.486714597222728e-05] },
    neptune: { gm: 1.52435910924974e-08, r: [16.804912254286567, -24.994559770700626, 0.12743176131437794], v: [0.002584653188600846, 0.0017694935546532851, -9.600376050969783e-05] },
    pluto: { gm: 2.17844105199052e-12, r: [-9.882489740060837, -27.96159763207616, 5.850652174965799], v: [0.0030341290310025577, -0.0015451934287378625, -0.0007122985182029794] },
  };

  /** Convert the [a,e,i,L,varpi,node] row to standard elements. */
  function standishToElements(row) {
    const [a, e, i, L, varpi, node] = row;
    return { a, e, i, node, argPeri: varpi - node, M: L - varpi };
  }

  /**
   * The Solar System.
   *   source: 'de421' (default) starts from JPL state vectors,
   *           'mean' starts from the Standish mean elements (Step 1 behavior)
   *   gr:     include the relativistic correction from the Sun (default true)
   *   oblateness: include Earth's J2 acting on the Moon (default true)
   *   tides:  include the tidal slowing of the Moon (default true)
   */
  function buildSolarSystem({ includePluto = true, source = 'de421', gr = true, oblateness = true, tides = true, scenario = 'none' } = {}) {
    const ids = Object.keys(PLANET_ELEMENTS).filter((id) => includePluto || id !== 'pluto');
    const sunStyle = { id: 'sun', name: 'Sun', type: 'star', color: '#ffd166', radiusKm: 695700 };
    const bodies = [];
    if (source === 'de421') {
      const sun = DE421_J2000.sun;
      bodies.push(Object.assign({}, sunStyle, { gm: sun.gm, r: sun.r.slice(), v: sun.v.slice() }));
      const list = ids.flatMap((id) => (id === 'earth' ? ['earth', 'moon'] : [id]));
      for (const id of list) {
        const b = DE421_J2000[id];
        const parentId = id === 'moon' ? 'earth' : 'sun';
        const P = DE421_J2000[parentId];
        const [name, color, radiusKm] = PLANET_STYLE[id];
        const rh = b.r.map((x, c) => x - P.r[c]), vh = b.v.map((x, c) => x - P.v[c]);
        // The Kepler baseline: for planets, JPL's mean elements, which is what a
        // Kepler based atlas draws. A Kepler ellipse fitted to this instant
        // (osculating elements) is a much worse baseline: Saturn's drifts 16
        // degrees in 200 years. For the Moon, osculating elements about Earth.
        const el = id === 'moon'
          ? stateToElements(rh, vh, P.gm + b.gm)
          : standishToElements(PLANET_ELEMENTS[id === 'earth' ? 'earth' : id]);
        bodies.push({ id, name: id === 'earth' ? 'Earth' : name, type: id === 'pluto' ? 'dwarf' : id === 'moon' ? 'moon' : 'planet',
          gm: b.gm, r: b.r.slice(), v: b.v.slice(), color, radiusKm, elements: el, parentId });
      }
    } else {
      bodies.push(Object.assign({}, sunStyle, { gm: GM_SUN, r: [0, 0, 0], v: [0, 0, 0] }));
      for (const id of ids) {
        const gm = gmFromKm(PLANET_GM_KM[id]);
        const el = standishToElements(PLANET_ELEMENTS[id]);
        const st = elementsToState(el, GM_SUN + gm); // heliocentric two body state
        const [name, color, radiusKm] = PLANET_STYLE[id];
        bodies.push({ id, name, type: id === 'pluto' ? 'dwarf' : 'planet', gm, r: st.r, v: st.v, color, radiusKm, elements: el });
      }
    }
    applyScenario(bodies, scenario);
    bodies.forEach((b) => { b.parent = b.parentId ? bodies.findIndex((q) => q.id === b.parentId) : 0; });
    const sys = new System(bodies, J2000).toBarycentric();
    sys.scenario = scenario;
    sys.gr = gr;
    const iE = sys.index('earth'), iM = sys.index('moon');
    if (oblateness && iE >= 0 && iM >= 0) sys.j2 = { iE, iM, J2: 1.0826359e-3, R: 6378.1366 / AU_KM };
    if (tides && iE >= 0 && iM >= 0) sys.tide = { iE, iM, ndot: -25.858 / 206264.806 / (36525 * 36525) };
    sys.source = source;
    sys.label = (source === 'de421' ? 'Solar System (JPL DE421 at J2000)' : 'Solar System (J2000 mean elements)') +
      (scenario !== 'none' ? ' · ' + SCENARIOS[scenario].label : '');
    sys.centralMu = (k) => sys.gm[sys.meta[k].parent] + sys.gm[k];
    return sys;
  }


  // ---------------------------------------------------------------- what if scenarios
  // Each scenario edits the body list after the real starting state is built
  // and before the system is shifted to its barycenter. Velocities are left
  // alone, so "what if Jupiter were heavier" means it becomes heavier instantly.
  const SCENARIOS = {
    none: { label: 'Real Solar System', note: '' },
    noJupiter: {
      label: 'Delete Jupiter',
      note: 'Jupiter vanishes. Zoom to Wobble: the Sun now loops around the barycenter far less, driven mostly by Saturn. Planet orbits barely change over centuries, because Jupiter mostly matters on much longer timescales.',
    },
    redDwarf: {
      label: 'Jupiter becomes a red dwarf',
      note: 'Jupiter is now 100 times heavier, about 0.1 solar masses. The Sun and "Jupiter" orbit each other, and every planet feels a second star. Earth and Mars hold on for now, but within a century Saturn is stretched into a long ellipse and Neptune goes eccentric. Watch the Kepler error climb.',
    },
    binaryStar: {
      label: 'Jupiter becomes a Sun twin',
      note: 'Jupiter now has the Sun\'s mass. The Solar System is a binary star 5 AU apart. The planets were never meant for this: within a century nearly every one is thrown out of the system.',
    },
    flyby: {
      label: 'A Sun like star passes 10 AU away',
      note: 'A star of one solar mass comes in from 120 AU at 20 km/s and passes about 10 AU from the Sun, roughly Saturn\'s distance, in 2027. Switch to Outer, Compressed, and center on Star (in the barycenter frame the whole Solar System gets dragged along). Saturn is flung onto an eccentric orbit, Uranus and Neptune end up unbound from the Sun, and the inner planets hardly notice.',
    },
  };
  function applyScenario(bodies, id) {
    if (!id || id === 'none') return;
    if (!SCENARIOS[id]) throw new Error('Unknown scenario: ' + id);
    const j = bodies.findIndex((b) => b.id === 'jupiter');
    if (id === 'noJupiter') bodies.splice(j, 1);
    if (id === 'redDwarf') { bodies[j].gm *= 100; bodies[j].name = 'Jupiter (red dwarf)'; bodies[j].color = '#ff6a3d'; bodies[j].radiusKm = 140000; bodies[j].elements = null; }
    if (id === 'binaryStar') { bodies[j].gm = bodies[0].gm; bodies[j].name = 'Jupiter (Sun twin)'; bodies[j].color = '#ffe08a'; bodies[j].radiusKm = 695700; bodies[j].type = 'star'; bodies[j].elements = null; }
    if (id === 'flyby') {
      const sun = bodies[0], gmStar = sun.gm;
      const vInf = 20 / AU_KM * 86400;                  // 20 km/s in AU/day
      const q = 10, d0 = 120;                           // target closest approach, start distance (AU)
      const k = (sun.gm + gmStar) / (vInf * vInf);       // gravitational focusing length
      const b = Math.sqrt((q + k) ** 2 - k * k);        // impact parameter for periapsis q
      // Come in along the ecliptic, tilted 20 degrees, aimed so it passes on the far side of the Sun.
      const tilt = 20 * DEG;
      const r = [sun.r[0] - d0, sun.r[1] + b * Math.cos(tilt), sun.r[2] + b * Math.sin(tilt)];
      const v = [sun.v[0] + vInf, sun.v[1], sun.v[2]];
      bodies.push({ id: 'star', name: 'Passing star', type: 'star', gm: gmStar, r, v, color: '#9ecbff', radiusKm: 695700, elements: null });
    }
  }

  // TRAPPIST-1, masses and periods from Agol et al. (2021).
  // Orbits are started circular and coplanar with evenly staggered phases:
  // the real transit phases arrive in Step 5.
  const TRAPPIST = {
    starMsun: 0.0898,
    planets: [
      ['b', 1.510826, 1.374], ['c', 2.421937, 1.308], ['d', 4.049219, 0.388],
      ['e', 6.101013, 0.692], ['f', 9.207540, 1.039], ['g', 12.352446, 1.321], ['h', 18.772866, 0.326],
    ],
  };
  const GM_EARTH_KM = 398600.435507;
  function buildTrappist1() {
    const gmStar = GM_SUN * TRAPPIST.starMsun;
    const colors = ['#ff9f6b', '#f5c26b', '#9bd36b', '#5ec2b7', '#5aa9e6', '#8f8be8', '#d78bd0'];
    const bodies = [{ id: 'trappist1', name: 'TRAPPIST-1', type: 'star', gm: gmStar, r: [0, 0, 0], v: [0, 0, 0], color: '#ff7b54', radiusKm: 0.1192 * 695700 }];
    TRAPPIST.planets.forEach(([letter, P, mEarth], k) => {
      const gm = gmFromKm(GM_EARTH_KM * mEarth);
      const mu = gmStar + gm;
      const a = Math.cbrt(mu * P * P / (4 * Math.PI * Math.PI));
      const el = { a, e: 0, i: 0, node: 0, argPeri: 0, M: (k * 137.508) % 360 }; // golden angle stagger
      const st = elementsToState(el, mu);
      bodies.push({ id: letter, name: 'TRAPPIST-1 ' + letter, type: 'planet', gm, r: st.r, v: st.v, color: colors[k], radiusKm: 6371, elements: el });
    });
    const sys = new System(bodies, J2000).toBarycentric();
    sys.label = 'TRAPPIST-1 (circular, illustrative phases)';
    sys.centralMu = (k) => gmStar + sys.gm[k];
    return sys;
  }

  const PRESETS = {
    solar: { label: 'Solar System', build: buildSolarSystem, defaultDt: 0.1, viewAU: 32, innerAU: 1.8 },
    trappist1: { label: 'TRAPPIST-1', build: buildTrappist1, defaultDt: 0.01, viewAU: 0.07, innerAU: 0.03 },
  };

  // ---------------------------------------------------------------- Kepler drift
  /**
   * Angle (degrees) between where pure Kepler motion says body k should be and
   * where the N body integration actually has it, both relative to its parent
   * (the star, or Earth for the Moon).
   * This is exactly the error a Kepler only atlas carries.
   */
  function keplerDrift(sys, k) {
    const el = sys.meta[k].elements;
    if (!el) return null;
    const kep = propagateKepler(el, sys.centralMu(k), sys.t - sys.t0).r;
    const nb = sys.relPos(k, sys.meta[k].parent);
    const dot = kep[0] * nb[0] + kep[1] * nb[1] + kep[2] * nb[2];
    const c = dot / (Math.hypot(...kep) * Math.hypot(...nb));
    return {
      angleDeg: Math.acos(Math.max(-1, Math.min(1, c))) / DEG,
      distKm: Math.hypot(kep[0] - nb[0], kep[1] - nb[1], kep[2] - nb[2]) * AU_KM,
    };
  }


  // ---------------------------------------------------------------- universal Kepler
  // Stumpff functions C(z), S(z) used by universal variable formulas.
  function stumpff(z) {
    if (z > 1e-4) { const q = Math.sqrt(z); return [(1 - Math.cos(q)) / z, (q - Math.sin(q)) / (q * q * q)]; }
    if (z < -1e-4) { const q = Math.sqrt(-z); return [(Math.cosh(q) - 1) / -z, (Math.sinh(q) - q) / (q * q * q)]; }
    return [0.5 - z / 24 + (z * z) / 720, 1 / 6 - z / 120 + (z * z) / 5040];
  }

  /**
   * Exact two body propagation of a state by dt days with universal variables
   * (any conic: ellipse, parabola, hyperbola). Updates r and v in place.
   * Returns false if the solver fails to converge.
   */
  function keplerStep(r, v, mu, dt) {
    const r0 = Math.hypot(r[0], r[1], r[2]);
    const v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    const rv = r[0] * v[0] + r[1] * v[1] + r[2] * v[2];
    const sm = Math.sqrt(mu), alpha = 2 / r0 - v2 / mu;
    let chi = alpha > 0 ? sm * dt * alpha : (sm * dt) / r0;
    if (alpha < -1e-12) {
      // Hyperbola: Vallado's starting guess, far better than sqrt(mu) dt / r0 over long spans
      const a = 1 / alpha, sg = dt >= 0 ? 1 : -1;
      const den = rv + sg * Math.sqrt(-mu * a) * (1 - r0 * alpha);
      const g0 = sg * Math.sqrt(-a) * Math.log((-2 * mu * alpha * dt) / den);
      if (isFinite(g0)) chi = g0;
    }
    let C = 0.5, S = 1 / 6, ok = false;
    for (let it = 0; it < 100; it++) {
      const z = alpha * chi * chi;[C, S] = stumpff(z);
      const chi2 = chi * chi, chi3 = chi2 * chi;
      const F = (rv / sm) * chi2 * C + (1 - alpha * r0) * chi3 * S + r0 * chi - sm * dt;
      const dF = (rv / sm) * chi * (1 - z * S) + (1 - alpha * r0) * chi2 * C + r0;
      const d = F / dF;
      chi -= d;
      if (Math.abs(d) < 1e-13 * Math.max(1, Math.abs(chi))) { ok = true; break; }
    }
    if (!ok || !isFinite(chi)) return false;
    [C, S] = stumpff(alpha * chi * chi);
    const chi2 = chi * chi, chi3 = chi2 * chi;
    const f = 1 - (chi2 / r0) * C, g = dt - (chi3 / sm) * S;
    const nx = f * r[0] + g * v[0], ny = f * r[1] + g * v[1], nz = f * r[2] + g * v[2];
    const rn = Math.hypot(nx, ny, nz);
    const fd = (sm / (rn * r0)) * (alpha * chi3 * S - chi), gd = 1 - (chi2 / rn) * C;
    const vx = fd * r[0] + gd * v[0], vy = fd * r[1] + gd * v[1], vz = fd * r[2] + gd * v[2];
    r[0] = nx; r[1] = ny; r[2] = nz; v[0] = vx; v[1] = vy; v[2] = vz;
    return true;
  }

  // ---------------------------------------------------------------- generic ODE
  /**
   * Adaptive Dormand Prince 5(4) for any system dy/dt = f(t, y, out).
   * opts: rtol, atol, h (initial), hMax, onStep(t, y) after each accepted step.
   * Returns the final state.
   */
  function solveODE(f, y0, t0, t1, opts = {}) {
    const N = y0.length, rtol = opts.rtol ?? 1e-10, atol = opts.atol ?? 1e-12, hMax = opts.hMax ?? Infinity;
    const y = Float64Array.from(y0), yt = new Float64Array(N);
    const k = [0, 1, 2, 3, 4, 5, 6].map(() => new Float64Array(N));
    const dir = t1 >= t0 ? 1 : -1;
    let t = t0, h = Math.abs(opts.h ?? (t1 - t0) / 100) || 1e-3, steps = 0;
    f(t, y, k[0]);
    while (dir * (t1 - t) > 1e-14 * Math.max(1, Math.abs(t1)) && steps < (opts.maxSteps ?? 1e7)) {
      const hh = Math.min(h, hMax, Math.abs(t1 - t)) * dir;
      for (let s = 1; s < 7; s++) {
        const row = DP.a[s];
        for (let q = 0; q < N; q++) { let acc = 0; for (let j = 0; j < s; j++) acc += row[j] * k[j][q]; yt[q] = y[q] + hh * acc; }
        f(t + DP.c[s] * hh, yt, k[s]);
      }
      let err = 0;
      for (let q = 0; q < N; q++) {
        let e = 0; for (let j = 0; j < 7; j++) e += DP.e[j] * k[j][q];
        const sc = atol + rtol * Math.max(Math.abs(y[q]), Math.abs(yt[q]));
        err = Math.max(err, Math.abs(hh * e) / sc);
      }
      const fac = err === 0 ? 5 : Math.min(5, Math.max(0.2, 0.9 * Math.pow(err, -0.2)));
      if (err <= 1) {
        y.set(yt); k[0].set(k[6]); t += hh; steps++;
        if (opts.onStep) opts.onStep(t, y);
        if (Math.abs(hh) >= h * 0.999 || fac < 1) h = Math.abs(hh) * fac;
      } else h = Math.abs(hh) * fac;
    }
    return { t, y, steps, h };
  }

  // ---------------------------------------------------------------- restricted three body problem
  /**
   * Circular restricted three body problem in the rotating frame, planar.
   * Units: separation 1, total mass 1, angular velocity 1 (one orbit = 2 pi).
   * The big body sits at (-mu, 0), the small one at (1 - mu, 0).
   */
  const CR3BP = {
    presets: {
      sunJupiter: { label: 'Sun and Jupiter', mu: 9.5388e-4, primary: 'Sun', secondary: 'Jupiter', periodDays: 4332.59 },
      sunEarth: { label: 'Sun and Earth', mu: 3.0035e-6, primary: 'Sun', secondary: 'Earth', periodDays: 365.256 },
      earthMoon: { label: 'Earth and Moon', mu: 0.0121506, primary: 'Earth', secondary: 'Moon', periodDays: 27.3217 },
      saturnTitan: { label: 'Saturn and Titan', mu: 2.366e-4, primary: 'Saturn', secondary: 'Titan', periodDays: 15.945 },
    },
    omega(mu, x, y) {
      const r1 = Math.hypot(x + mu, y), r2 = Math.hypot(x - 1 + mu, y);
      return 0.5 * (x * x + y * y) + (1 - mu) / r1 + mu / r2;
    },
    grad(mu, x, y) {
      const dx1 = x + mu, dx2 = x - 1 + mu;
      const r1 = Math.hypot(dx1, y), r2 = Math.hypot(dx2, y);
      const a = (1 - mu) / (r1 * r1 * r1), b = mu / (r2 * r2 * r2);
      return [x - a * dx1 - b * dx2, y - a * y - b * y];
    },
    /** Jacobi constant C = 2 Omega - v^2 for state [x, y, vx, vy]. Conserved. */
    jacobi(mu, s) { return 2 * CR3BP.omega(mu, s[0], s[1]) - (s[2] * s[2] + s[3] * s[3]); },
    /** Equations of motion including the Coriolis terms. */
    deriv(mu) {
      return (t, s, out) => {
        const [gx, gy] = CR3BP.grad(mu, s[0], s[1]);
        out[0] = s[2]; out[1] = s[3]; out[2] = 2 * s[3] + gx; out[3] = -2 * s[2] + gy;
      };
    },
    /** The five Lagrange points: [{ name, x, y, C }]. */
    lagrangePoints(mu) {
      const fx = (x) => x - ((1 - mu) * (x + mu)) / Math.abs(x + mu) ** 3 - (mu * (x - 1 + mu)) / Math.abs(x - 1 + mu) ** 3;
      const dfx = (x) => 1 + (2 * (1 - mu)) / Math.abs(x + mu) ** 3 + (2 * mu) / Math.abs(x - 1 + mu) ** 3;
      const newton = (x) => { for (let i = 0; i < 100; i++) { const d = fx(x) / dfx(x); x -= d; if (Math.abs(d) < 1e-15) break; } return x; };
      const h = Math.cbrt(mu / 3);
      const pts = [
        { name: 'L1', x: newton(1 - mu - h), y: 0 },
        { name: 'L2', x: newton(1 - mu + h), y: 0 },
        { name: 'L3', x: newton(-1 - (5 * mu) / 12), y: 0 },
        { name: 'L4', x: 0.5 - mu, y: Math.sqrt(3) / 2 },
        { name: 'L5', x: 0.5 - mu, y: -Math.sqrt(3) / 2 },
      ];
      pts.forEach((p) => { p.C = 2 * CR3BP.omega(mu, p.x, p.y); });
      return pts;
    },
    /**
     * Ready made starting states. A particle placed at rest in the rotating
     * frame on a circle of radius 1 + dr, at angle theta (degrees) from the
     * small body, drifts slowly relative to it: tiny dr near L4 gives a tadpole,
     * larger dr a horseshoe. Values tuned per preset for a clear picture.
     */
    orbitPresets(mu) {
      const s = Math.sqrt(mu);
      const at = (thetaDeg, dr) => {
        const th = thetaDeg * DEG, R = 1 + dr;
        // circular speed at R in the inertial frame is R^-1/2; the rotating frame subtracts R
        const vt = 1 / Math.sqrt(R) - R;
        return [R * Math.cos(th) - mu, R * Math.sin(th), -vt * Math.sin(th), vt * Math.cos(th)];
      };
      const libration = (2 * Math.PI) / Math.sqrt((27 * mu) / 4);   // small tadpole period
      const out = {
        tadpole: { label: 'Tadpole around L4', state: at(60, 0.6 * s), duration: 2.5 * libration },
      };
      // Horseshoes need a small mass ratio; for Earth and Moon they are not stable.
      if (mu < 0.005) out.horseshoe = { label: 'Horseshoe', state: at(180, 0.4 * s), duration: 16 / (0.4 * s) };
      return out;
    },
  };

  // ---------------------------------------------------------------- Lambert
  /**
   * Lambert's problem: the orbit that goes from r1 to r2 in dt (days) around
   * a body with gravitational parameter mu. Single revolution, prograde.
   * Universal variable method (Bate, Mueller and White; Curtis algorithm 5.2),
   * solved by bracketing and bisection so it never diverges.
   * Returns { v1, v2 } in AU/day or null when no single revolution solution exists.
   */
  function lambert(r1, r2, dt, mu) {
    // Universal variable Lambert solver, prograde, single revolution, any conic
    // (ellipse, parabola or hyperbola). F(z) increases with z, so bisection on z
    // between a hyperbolic lower bound and the one revolution limit is exact.
    const R1 = Math.hypot(...r1), R2 = Math.hypot(...r2);
    const cz = r1[0] * r2[1] - r1[1] * r2[0];
    const cosd = Math.max(-1, Math.min(1, (r1[0] * r2[0] + r1[1] * r2[1] + r1[2] * r2[2]) / (R1 * R2)));
    let dth = Math.acos(cosd);
    if (cz < 0) dth = 2 * Math.PI - dth;
    if (1 - cosd < 1e-12) return null;
    const A = Math.sin(dth) * Math.sqrt((R1 * R2) / (1 - cosd));
    if (Math.abs(A) < 1e-12) return null;
    const sm = Math.sqrt(mu);
    const y = (z) => { const [C, S] = stumpff(z); return R1 + R2 + (A * (z * S - 1)) / Math.sqrt(C); };
    // Where y < 0 there is no solution: F returns NaN there and the scan skips it.
    const F = (z) => { const [C, S] = stumpff(z); const yy = R1 + R2 + (A * (z * S - 1)) / Math.sqrt(C); if (yy < 0) return NaN; return Math.pow(yy / C, 1.5) * S + A * Math.sqrt(yy) - sm * dt; };
    const zMax = 4 * Math.PI * Math.PI - 1e-9, zMin = -4 * Math.PI * Math.PI;
    // Scan for the first sign change in F where y >= 0, then bisect.
    let zPrev = zMin, fPrev = F(zPrev), lo = null, hi = null;
    const N = 120;
    for (let i = 1; i <= N; i++) {
      const z = zMin + (i / N) * (zMax - zMin);
      const fz = F(z);
      // a NaN (no solution, y < 0) below the root counts as the negative side
      if (!(fPrev > 0) && isFinite(fz) && fz >= 0) { lo = zPrev; hi = z; break; }
      zPrev = z; fPrev = fz;
    }
    if (lo === null && F(zMin) > 0) {
      // Fast, strongly hyperbolic transfer (an escape leg): the root lies below the scan.
      hi = zMin; lo = 2 * zMin;
      while (F(lo) > 0 && lo > -1e8) { hi = lo; lo *= 2; }
      if (!(F(lo) <= 0)) lo = null;
    }
    if (lo === null) return null;
    for (let i = 0; i < 200 && hi - lo > 1e-14 * Math.max(1, Math.abs(lo)); i++) { const m = 0.5 * (lo + hi), fm = F(m); if (!isFinite(fm) || fm < 0) lo = m; else hi = m; }
    const z = 0.5 * (lo + hi), yy = y(z);
    const f = 1 - yy / R1, g = A * Math.sqrt(yy / mu), gd = 1 - yy / R2;
    const v1 = [0, 1, 2].map((c) => (r2[c] - f * r1[c]) / g);
    const v2 = [0, 1, 2].map((c) => (gd * r2[c] - r1[c]) / g);
    return { v1, v2 };
  }

  // ---------------------------------------------------------------- sky events (as seen from Earth)
  /**
   * Find what an observer at Earth's center sees happen in the sky between jd0 and jd1:
   *   opposition         a planet beyond Earth opposite the Sun (geocentric longitude 180 deg from it)
   *   conjunction        a planet lined up with the Sun (inferior or superior for Mercury and Venus)
   *   transit            Mercury or Venus crossing the Sun's face: contact and greatest transit times
   *   elongation         Mercury or Venus at greatest angle from the Sun (east = evening, west = morning)
   *   planetConjunction  two planets passing each other (equal longitude), with their closest separation
   * posFn(id, jd) -> heliocentric ecliptic J2000 position (AU) of 'earth' and the planets; for
   * exact transit times, pass Earth's own position rather than the Earth Moon barycenter.
   * Directions include light time. Returns events sorted by time:
   *   { type, jd, body?, bodies?, ...details }.
   */
  const SKY_SUN_RADIUS_KM = 695700, SKY_RADIUS_KM = { mercury: 2439.7, venus: 6051.8 };
  const SKY_OUTER = ['mars', 'jupiter', 'saturn', 'uranus', 'neptune'], SKY_INNER = ['mercury', 'venus'];
  function findSkyEvents(posFn, jd0, jd1, opts = {}) {
    const types = opts.types || ['opposition', 'conjunction', 'transit', 'elongation', 'planetConjunction'];
    const pairBodies = opts.pairBodies || ['mercury', 'venus', 'mars', 'jupiter', 'saturn'];
    const maxPairSepDeg = opts.maxPairSepDeg ?? 3;
    const want = (t) => types.includes(t);
    const LT = 1 / C_AU_DAY;   // days per AU
    // geocentric direction (unit vector) and distance of a planet, with light time
    function geo(id, jd) {
      const e = posFn('earth', jd);
      let p = posFn(id, jd), d = Math.hypot(p[0] - e[0], p[1] - e[1], p[2] - e[2]);
      p = posFn(id, jd - d * LT);
      const g = [p[0] - e[0], p[1] - e[1], p[2] - e[2]]; d = Math.hypot(...g);
      return { u: g.map((x) => x / d), d, e };
    }
    const sunDir = (e) => { const d = Math.hypot(...e); return { u: e.map((x) => -x / d), d }; };
    const lon = (u) => Math.atan2(u[1], u[0]);
    const wrap = (a) => { a = (a + Math.PI) % (2 * Math.PI); if (a < 0) a += 2 * Math.PI; return a - Math.PI; };
    const angle = (a, b) => Math.acos(Math.max(-1, Math.min(1, a[0] * b[0] + a[1] * b[1] + a[2] * b[2])));
    // longitude of a body minus longitude of the Sun (or another body), wrapped to (-pi, pi]
    const dLonSun = (id, jd) => { const g = geo(id, jd); return wrap(lon(g.u) - lon(sunDir(g.e).u)); };
    const dLonPair = (a, b, jd) => wrap(lon(geo(a, jd).u) - lon(geo(b, jd).u));
    const elong = (id, jd) => { const g = geo(id, jd); return angle(g.u, sunDir(g.e).u); };
    const sepPair = (a, b, jd) => angle(geo(a, jd).u, geo(b, jd).u);
    const sepSun = (id, jd) => { const g = geo(id, jd); return angle(g.u, sunDir(g.e).u); };

    // zero crossings of f (wrapped angle), ignoring the jump at +-pi; refined to ~1 minute
    function roots(f, step) {
      const out = []; let t = jd0, ft = f(t);
      while (t < jd1) {
        const t2 = Math.min(t + step, jd1), f2 = f(t2);
        if (Math.sign(ft) !== Math.sign(f2) && Math.abs(ft) < 1.5 && Math.abs(f2) < 1.5) {
          let a = t, b = t2, fa = ft;
          for (let i = 0; i < 40 && b - a > 1e-4; i++) { const m = 0.5 * (a + b), fm = f(m); if (Math.sign(fm) === Math.sign(fa)) { a = m; fa = fm; } else b = m; }
          out.push(0.5 * (a + b));
        }
        t = t2; ft = f2;
      }
      return out;
    }
    // local extremum of g near t (golden section on [t - w, t + w]); sign +1 max, -1 min
    function extremum(g, t, w, sign) {
      let a = t - w, b = t + w; const r = (Math.sqrt(5) - 1) / 2;
      let c = b - r * (b - a), d = a + r * (b - a), fc = sign * g(c), fd = sign * g(d);
      for (let i = 0; i < 60 && b - a > 1e-5; i++) {
        if (fc > fd) { b = d; d = c; fd = fc; c = b - r * (b - a); fc = sign * g(c); }
        else { a = c; c = d; fc = fd; d = a + r * (b - a); fd = sign * g(d); }
      }
      const x = 0.5 * (a + b); return { jd: x, value: g(x) };
    }
    const events = [];
    const DEGR = 180 / Math.PI;
    if (want('opposition') || want('conjunction')) {
      for (const id of SKY_OUTER) {
        if (want('opposition')) for (const jd of roots((t) => wrap(dLonSun(id, t) - Math.PI), 2)) {
          const g = geo(id, jd); events.push({ type: 'opposition', jd, body: id, distanceAU: g.d });
        }
        if (want('conjunction')) for (const jd of roots((t) => dLonSun(id, t), 2)) events.push({ type: 'conjunction', jd, body: id, kind: 'superior', distanceAU: geo(id, jd).d });
      }
    }
    for (const id of SKY_INNER) {
      const step = id === 'mercury' ? 0.5 : 1;
      const conj = (want('conjunction') || want('transit')) ? roots((t) => dLonSun(id, t), step) : [];
      for (const jd of conj) {
        const g = geo(id, jd), inferior = g.d < Math.hypot(...g.e);
        if (want('conjunction')) events.push({ type: 'conjunction', jd, body: id, kind: inferior ? 'inferior' : 'superior', distanceAU: g.d });
        if (!inferior || !want('transit')) continue;
        // closest approach to the Sun's center, and whether it is inside the disk
        const best = extremum((t) => sepSun(id, t), jd, 0.6, -1);
        const gb = geo(id, best.jd), sunR = Math.asin(SKY_SUN_RADIUS_KM / (AU_KM * Math.hypot(...gb.e)));
        const plR = Math.asin(SKY_RADIUS_KM[id] / (AU_KM * gb.d));
        if (best.value >= sunR + plR) continue;
        // contacts: separation equals sunR + plR (I, IV) and sunR - plR (II, III)
        const cross = (target, from, to) => { let a = from, b = to; const fa0 = sepSun(id, a) - target; for (let i = 0; i < 50 && Math.abs(b - a) > 1e-6; i++) { const m = 0.5 * (a + b); if (Math.sign(sepSun(id, m) - target) === Math.sign(fa0)) a = m; else b = m; } return 0.5 * (a + b); };
        const span = 0.5;
        const c1 = cross(sunR + plR, best.jd - span, best.jd), c4 = cross(sunR + plR, best.jd + span, best.jd);
        const inner = best.value < sunR - plR;
        events.push({ type: 'transit', jd: best.jd, body: id, minSepArcsec: best.value * DEGR * 3600, sunRadiusArcsec: sunR * DEGR * 3600, planetRadiusArcsec: plR * DEGR * 3600,
          contacts: { I: c1, II: inner ? cross(sunR - plR, best.jd - span, best.jd) : null, III: inner ? cross(sunR - plR, best.jd + span, best.jd) : null, IV: c4 }, durationHours: (c4 - c1) * 24 });
      }
      if (want('elongation')) {
        // greatest elongation: the elongation rate changes sign; find maxima between conjunctions
        const dE = (t) => elong(id, t + 0.05) - elong(id, t - 0.05);
        for (const jd of roots((t) => dE(t) * 50, step)) {
          if (dE(jd - 1) < 0) continue;  // a minimum (conjunction), not a maximum
          const best = extremum((t) => elong(id, t), jd, 1, +1);
          events.push({ type: 'elongation', jd: best.jd, body: id, elongationDeg: best.value * DEGR, side: dLonSun(id, best.jd) > 0 ? 'east' : 'west' });
        }
      }
    }
    if (want('planetConjunction')) {
      for (let i = 0; i < pairBodies.length; i++) for (let j = i + 1; j < pairBodies.length; j++) {
        const a = pairBodies[i], b = pairBodies[j];
        const step = a === 'mercury' || b === 'mercury' ? 0.5 : 1;
        for (const jd of roots((t) => dLonPair(a, b, t), step)) {
          const best = extremum((t) => sepPair(a, b, t), jd, 1.5, -1);
          const sepDeg = best.value * DEGR;
          const great = (a === 'jupiter' && b === 'saturn');
          if (sepDeg > maxPairSepDeg && !great) continue;
          events.push({ type: 'planetConjunction', jd: best.jd, bodies: [a, b], separationDeg: sepDeg, elongationDeg: elong(a, best.jd) * DEGR, great });
        }
      }
    }
    return events.filter((e) => e.jd >= jd0 && e.jd <= jd1).sort((x, y) => x.jd - y.jd);
  }

  // ---------------------------------------------------------------- resonances
  /**
   * The simple fraction j:k (outer period : inner period, j > k) nearest to Pout / Pin,
   * among fractions with k <= maxDen and order j - k <= maxOrder. offset is the fractional
   * distance from it ((ratio - j/k) / (j/k)).
   */
  function nearestRatio(Pin, Pout, { maxDen = 6, maxOrder = 3 } = {}) {
    const r = Pout / Pin; let best = null;
    for (let k = 1; k <= maxDen; k++) for (let j = k + 1; j <= k + maxOrder; j++) {
      const off = (r - j / k) / (j / k);
      if (!best || Math.abs(off) < Math.abs(best.offset) - 1e-12) best = { j, k, ratio: r, offset: off };
    }
    return best;
  }
  /**
   * Three body (Laplace like) relation for three planets in order of period: the small
   * integers p, q for which p/P1 - (p+q)/P2 + q/P3 is closest to zero. Its angle
   * phi = p*lambda1 - (p+q)*lambda2 + q*lambda3 then changes only slowly; if it stays
   * within a range instead of cycling through 360 degrees, the three are locked together.
   * Returns { p, q, freq (cycles/day), superPeriodDays, relative (|freq| / (1/P2)) }.
   */
  function laplaceRelation(P1, P2, P3, { maxPQ = 4 } = {}) {
    let best = null;
    for (let p = 1; p <= maxPQ; p++) for (let q = 1; q <= maxPQ; q++) {
      const f = p / P1 - (p + q) / P2 + q / P3, rel = Math.abs(f) * P2;
      // prefer the smallest integers that are nearly as good
      if (!best || rel < best.relative * 0.5 || (rel < best.relative * 1.5 && p + q < best.p + best.q)) best = { p, q, freq: f, superPeriodDays: Math.abs(1 / f), relative: rel };
    }
    return best;
  }
  /** Mean longitude (radians) of each body relative to body 0, for coplanar systems (z ignored). */
  function meanLongitudes(sys) {
    const out = [null], k0 = sys.nStars || 1;
    for (let k = 1; k < k0; k++) out.push(null);   // (the second star of a binary)
    for (let k = k0; k < sys.n; k++) {
      const q = sys.relCentral(k), r = q.r, v = q.v, mu = sys.centralMu ? sys.centralMu(k) : sys.gm[0] + sys.gm[k];
      const rr = Math.hypot(r[0], r[1]), v2 = v[0] * v[0] + v[1] * v[1], rv = r[0] * v[0] + r[1] * v[1];
      const ex = ((v2 - mu / rr) * r[0] - rv * v[0]) / mu, ey = ((v2 - mu / rr) * r[1] - rv * v[1]) / mu, e = Math.min(0.999, Math.hypot(ex, ey));
      const varpi = Math.atan2(ey, ex), nu = Math.atan2(r[1], r[0]) - varpi;
      const E = 2 * Math.atan2(Math.sqrt(1 - e) * Math.sin(nu / 2), Math.sqrt(1 + e) * Math.cos(nu / 2));
      out.push(varpi + E - e * Math.sin(E));
    }
    return out;
  }

  // ---------------------------------------------------------------- small bodies as test particles
  /**
   * Acceleration of a massless body in the heliocentric frame: the Sun, plus every
   * planet's pull, minus the pull those planets exert on the Sun (the frame's own
   * acceleration). planets(t) -> [{ gm, r: [x, y, z] heliocentric }].
   */
  function testParticleForce(planets, gmSun) {
    return (t, y, out) => {
      const x = y[0], yy = y[1], z = y[2], r2 = x * x + yy * yy + z * z, r = Math.sqrt(r2), k = -gmSun / (r2 * r);
      let ax = k * x, ay = k * yy, az = k * z;
      for (const p of planets(t)) {
        const px = p.r[0], py = p.r[1], pz = p.r[2];
        const dx = px - x, dy = py - yy, dz = pz - z, d2 = dx * dx + dy * dy + dz * dz, f = p.gm / (d2 * Math.sqrt(d2));
        const R2 = px * px + py * py + pz * pz, g = p.gm / (R2 * Math.sqrt(R2));
        ax += f * dx - g * px; ay += f * dy - g * py; az += f * dz - g * pz;
      }
      out[0] = y[3]; out[1] = y[4]; out[2] = y[5]; out[3] = ax; out[4] = ay; out[5] = az;
    };
  }
  /**
   * Integrate a massless body from its state at t0 backward to tFrom and forward to tTo
   * among moving planets (planets(t) as above). Records every accepted step; at(t)
   * interpolates between steps with cubic Hermite polynomials in position and velocity.
   * Returns { t, at(t) -> { r, v }, steps }.
   */
  function integrateTestParticle({ planets, gmSun = GM_SUN, r0, v0, t0, tFrom, tTo, rtol = 1e-12, atol = 1e-15, hMax = 20 }) {
    const f = testParticleForce(planets, gmSun), y0 = [...r0, ...v0];
    // the steps go straight into growing typed arrays (7 numbers a step): a body near the Sun takes over a
    // million steps across the 800 years, and one small array per step needed several hundred MB
    const grow = () => { let t = new Float64Array(4096), y = new Float64Array(4096 * 6), n = 0;
      return { push(tt, yy) { if (n === t.length) { const t2 = new Float64Array(n * 2), y2 = new Float64Array(n * 12); t2.set(t); y2.set(y); t = t2; y = y2; }
        t[n] = tt; for (let c = 0; c < 6; c++) y[6 * n + c] = yy[c]; n++; }, get n() { return n; }, get t() { return t; }, get y() { return y; } }; };
    const back = grow(), fwd = grow();
    if (tFrom < t0) solveODE(f, y0, t0, tFrom, { rtol, atol, hMax, maxSteps: 5e6, onStep: (t, y) => back.push(t, y) });
    if (tTo > t0) solveODE(f, y0, t0, tTo, { rtol, atol, hMax, maxSteps: 5e6, onStep: (t, y) => fwd.push(t, y) });
    const N = back.n + 1 + fwd.n, T = new Float64Array(N), S = new Float64Array(N * 6);
    for (let k = 0; k < back.n; k++) { const j = back.n - 1 - k; T[k] = back.t[j]; for (let c = 0; c < 6; c++) S[6 * k + c] = back.y[6 * j + c]; }
    T[back.n] = t0; for (let c = 0; c < 6; c++) S[6 * back.n + c] = y0[c];
    for (let k = 0; k < fwd.n; k++) { const i = back.n + 1 + k; T[i] = fwd.t[k]; for (let c = 0; c < 6; c++) S[6 * i + c] = fwd.y[6 * k + c]; }
    const rows = { length: N };
    function at(t) {
      let lo = 0, hi = T.length - 1;
      if (t <= T[0]) hi = 1; else if (t >= T[hi]) lo = hi - 1;
      else while (hi - lo > 1) { const m = (lo + hi) >> 1; if (T[m] <= t) lo = m; else hi = m; }
      const h = T[hi] - T[lo], u = (t - T[lo]) / h, u2 = u * u, u3 = u2 * u;
      const h00 = 2 * u3 - 3 * u2 + 1, h10 = u3 - 2 * u2 + u, h01 = -2 * u3 + 3 * u2, h11 = u3 - u2;
      const g00 = (6 * u2 - 6 * u) / h, g10 = 3 * u2 - 4 * u + 1, g01 = (-6 * u2 + 6 * u) / h, g11 = 3 * u2 - 2 * u;
      const r = [0, 0, 0], v = [0, 0, 0];
      for (let c = 0; c < 3; c++) {
        const p0 = S[6 * lo + c], p1 = S[6 * hi + c], m0 = S[6 * lo + 3 + c], m1 = S[6 * hi + 3 + c];
        r[c] = h00 * p0 + h10 * h * m0 + h01 * p1 + h11 * h * m1;
        v[c] = g00 * p0 + g10 * m0 + g01 * p1 + g11 * m1;
      }
      return { r, v };
    }
    return { t: T, at, steps: rows.length };
  }
  /**
   * Compress a smooth path into Chebyshev segments of variable length, each within tol
   * (AU) of the path: long where the body moves slowly, short near perihelion.
   * pos(t) -> [x, y, z]. Returns [{ a, b, c: Float64Array(3n) }] with c laid out x..., y..., z...
   */
  function chebFitAdaptive(pos, a, b, { deg = 12, tol = 1e-7, maxLen = 512, minLen = 1 / 96 } = {}) {
    const n = deg + 1, out = [];
    const theta = Array.from({ length: n }, (_, k) => (Math.PI * (k + 0.5)) / n);
    const evalC = (c, x) => {
      const r = [0, 0, 0];
      for (let axis = 0; axis < 3; axis++) {
        let b1 = 0, b2 = 0; const o = axis * n;
        for (let j = n - 1; j >= 1; j--) { const t = 2 * x * b1 - b2 + c[o + j]; b2 = b1; b1 = t; }
        r[axis] = x * b1 - b2 + c[o];
      }
      return r;
    };
    function fit(lo, hi) {
      const mid = (lo + hi) / 2, half = (hi - lo) / 2;
      const vals = theta.map((th) => pos(mid + half * Math.cos(th)));
      const c = new Float64Array(3 * n);
      for (let axis = 0; axis < 3; axis++) for (let j = 0; j < n; j++) {
        let s = 0; for (let k = 0; k < n; k++) s += vals[k][axis] * Math.cos(j * theta[k]);
        c[axis * n + j] = (j === 0 ? 1 : 2) * s / n;
      }
      let err = 0;
      for (let k = 0; k <= 2 * n; k++) {
        const x = -1 + k / n, q = evalC(c, x), r = pos(mid + half * x);
        err = Math.max(err, Math.hypot(q[0] - r[0], q[1] - r[1], q[2] - r[2]));
      }
      if (err > tol && hi - lo > minLen) { fit(lo, mid); fit(mid, hi); }
      else out.push({ a: lo, b: hi, c, err });
    }
    for (let t = a; t < b; t += maxLen) fit(t, Math.min(b, t + maxLen));
    return out;
  }

  // ---------------------------------------------------------------- spacecraft (patched conics)
  /**
   * A trajectory through a sequence of fixed points in time and space, for
   * example launch, flybys and a measured position: each leg between consecutive
   * nodes is the Lambert transfer orbit around the central body (the real path a
   * coasting spacecraft follows between planetary encounters). nodes: [{ jd, r }].
   * Before the first node there is no state; after the last, the final leg's
   * arrival state coasts on along its own conic.
   * Returns { legs, state(jd) -> { r, v } | null, sample(jd0, jd1, n) -> [r...] }.
   */
  function patchedConicTrajectory(nodes, mu) {
    const legs = [];
    for (let i = 0; i < nodes.length - 1; i++) {
      const a = nodes[i], b = nodes[i + 1], L = lambert(a.r, b.r, b.jd - a.jd, mu);
      if (!L) throw new Error('No transfer orbit between nodes ' + i + ' and ' + (i + 1));
      legs.push({ jd0: a.jd, jd1: b.jd, r0: a.r.slice(), v0: L.v1, r1: b.r.slice(), v1: L.v2 });
    }
    function state(jd) {
      if (!legs.length || jd < legs[0].jd0) return null;
      let L = legs[legs.length - 1], r, v, dt;
      if (jd > L.jd1) { r = L.r1.slice(); v = L.v1.slice(); dt = jd - L.jd1; }
      else {
        L = legs.find((l) => jd <= l.jd1);
        // propagate from whichever end of the leg is closer (better conditioned)
        if (jd - L.jd0 <= L.jd1 - jd) { r = L.r0.slice(); v = L.v0.slice(); dt = jd - L.jd0; }
        else { r = L.r1.slice(); v = L.v1.slice(); dt = jd - L.jd1; }
      }
      if (dt !== 0 && !keplerStep(r, v, mu, dt)) return null;
      return { r, v };
    }
    function sample(jd0, jd1, n) {
      const out = [];
      for (let k = 0; k <= n; k++) { const s = state(jd0 + ((jd1 - jd0) * k) / n); if (s) out.push(s.r); }
      return out;
    }
    return { legs, state, sample };
  }

  /**
   * The planet centered hyperbola of a gravity assist, from the spacecraft's
   * velocity relative to the planet before and after (v infinity in and out,
   * from the heliocentric legs either side). The two asymptotes fix the plane and
   * orientation; the bend between them fixes the closest approach through
   * sin(turn/2) = 1 / (1 + rp vinf^2 / mu). Pass rp to use a measured closest
   * approach instead (the bend is then only used for orientation).
   * Units are whatever vIn, vOut and mu use (for example km and km/s).
   * Returns { vInf, turnDeg, rpFromTurn, rp, periapsis: { r, v }, position(dt) }.
   */
  function flybyHyperbola(vIn, vOut, mu, { rp } = {}) {
    const nIn = Math.hypot(...vIn), nOut = Math.hypot(...vOut);
    const ui = vIn.map((x) => x / nIn), uo = vOut.map((x) => x / nOut);
    const vInf = (nIn + nOut) / 2;
    const cosT = Math.max(-1, Math.min(1, ui[0] * uo[0] + ui[1] * uo[1] + ui[2] * uo[2])), turn = Math.acos(cosT);
    const rpFromTurn = turn > 1e-9 ? (mu / (vInf * vInf)) * (1 / Math.sin(turn / 2) - 1) : Infinity;
    const rpUse = rp || rpFromTurn;
    // Closest approach lies opposite the total velocity change; the velocity there bisects the asymptotes.
    const d = ui.map((x, k) => x - uo[k]), nd = Math.hypot(...d);
    const p = nd > 1e-12 ? d.map((x) => x / nd) : null;
    const w0 = ui.map((x, k) => x + uo[k]), nw = Math.hypot(...w0), w = w0.map((x) => x / nw);
    const vp = Math.sqrt(vInf * vInf + (2 * mu) / rpUse);
    const periapsis = p ? { r: p.map((x) => x * rpUse), v: w.map((x) => x * vp) } : null;
    function position(dt) {
      if (!periapsis) return null;
      const r = periapsis.r.slice(), v = periapsis.v.slice();
      return keplerStep(r, v, mu, dt) ? r : null;
    }
    return { vInf, vInfIn: nIn, vInfOut: nOut, turnDeg: turn / DEG, rpFromTurn, rp: rpUse, periapsis, position };
  }

  /**
   * Heliocentric daily states of the given bodies from the validated N body
   * model, starting at jdStart for `days` days. Returns { jd0, days, get(id, d) }.
   */
  function ephemerisTable(ids, jdStart, days, { dt = 0.2 } = {}) {
    const sys = buildSolarSystem();
    const integ = createIntegrator('yoshida4', { dt });
    integ.advanceTo(sys, jdStart);
    // fixed step may stop short of jdStart; finish exactly with the adaptive method
    if (sys.t !== jdStart) createIntegrator('dopri5', { rtol: 1e-12 }).advanceTo(sys, jdStart);
    const idx = ids.map((id) => sys.index(id)), w = ids.length * 6;
    const data = new Float64Array((days + 1) * w);
    const fine = createIntegrator('dopri5', { rtol: 1e-11 });
    for (let d = 0; d <= days; d++) {
      if (d > 0) fine.advanceTo(sys, jdStart + d);
      idx.forEach((k, j) => {
        for (let c = 0; c < 3; c++) {
          data[d * w + 6 * j + c] = sys.pos[3 * k + c] - sys.pos[c];
          data[d * w + 6 * j + 3 + c] = sys.vel[3 * k + c] - sys.vel[c];
        }
      });
    }
    return {
      jd0: jdStart, days, gmSun: sys.gm[0],
      get(id, d) { const j = ids.indexOf(id), o = d * w + 6 * j; return { r: [data[o], data[o + 1], data[o + 2]], v: [data[o + 3], data[o + 4], data[o + 5]] }; },
    };
  }

  /**
   * Porkchop grid: for every (departure day, time of flight) pair, the Lambert
   * transfer from `from` to `to`. Reports launch energy C3 (km^2/s^2) and
   * arrival excess speed v_inf (km/s). NaN where no transfer exists.
   */
  function porkchop({ from = 'earth', to = 'mars', depStart, depDays = 730, tofMin = 100, tofMax = 450, depStep = 4, tofStep = 4, table } = {}) {
    const nDep = Math.floor(depDays / depStep) + 1, nTof = Math.floor((tofMax - tofMin) / tofStep) + 1;
    table = table || ephemerisTable([from, to], depStart, depDays + tofMax);
    const kms = AU_KM / 86400;
    const c3 = new Float32Array(nDep * nTof).fill(NaN), vinf = new Float32Array(nDep * nTof).fill(NaN);
    for (let i = 0; i < nDep; i++) {
      const d = i * depStep, A = table.get(from, d);
      for (let j = 0; j < nTof; j++) {
        const tof = tofMin + j * tofStep, B = table.get(to, d + tof);
        const sol = lambert(A.r, B.r, tof, table.gmSun);
        if (!sol) continue;
        const dv1 = Math.hypot(sol.v1[0] - A.v[0], sol.v1[1] - A.v[1], sol.v1[2] - A.v[2]) * kms;
        const dv2 = Math.hypot(sol.v2[0] - B.v[0], sol.v2[1] - B.v[1], sol.v2[2] - B.v[2]) * kms;
        c3[i * nTof + j] = dv1 * dv1; vinf[i * nTof + j] = dv2;
      }
    }
    let best = -1; for (let q = 0; q < c3.length; q++) if (c3[q] === c3[q] && (best < 0 || c3[q] < c3[best])) best = q;
    return {
      from, to, depStart, depStep, tofMin, tofStep, nDep, nTof, c3, vinf,
      best: best < 0 ? null : { dep: depStart + Math.floor(best / nTof) * depStep, tof: tofMin + (best % nTof) * tofStep, c3: c3[best], vinf: vinf[best] },
    };
  }


  /**
   * Launch windows in a porkchop grid: for each departure day the cheapest flight
   * (lowest C3), then the departures where that is lowest within half a synodic period
   * either side. Returns [{ dep, tof, arrive, c3, vinf }] sorted by date.
   */
  function launchWindows(pc, synodicDays) {
    const best = [];
    for (let i = 0; i < pc.nDep; i++) {
      let b = -1;
      for (let j = 0; j < pc.nTof; j++) { const q = i * pc.nTof + j, c = pc.c3[q]; if (c === c && (b < 0 || c < pc.c3[b])) b = q; }
      best.push(b);
    }
    const half = Math.max(1, Math.round((synodicDays / 2) / pc.depStep)), out = [];
    for (let i = 0; i < pc.nDep; i++) {
      const q = best[i]; if (q < 0) continue;
      let isMin = true;
      for (let k = Math.max(0, i - half); k <= Math.min(pc.nDep - 1, i + half) && isMin; k++) if (k !== i && best[k] >= 0 && pc.c3[best[k]] < pc.c3[q]) isMin = false;
      // a minimum at the edge of the scan may just be the slope of a window outside it
      if (!isMin || i === 0 || i === pc.nDep - 1) continue;
      const tof = pc.tofMin + (q % pc.nTof) * pc.tofStep, dep = pc.depStart + i * pc.depStep;
      out.push({ dep, tof, arrive: dep + tof, c3: pc.c3[q], vinf: pc.vinf[q] });
    }
    return out;
  }

  // ---------------------------------------------------------------- asteroid swarm
  /**
   * Test particle kernel for the asteroid belt. Fully self contained (it uses
   * nothing from outside its own body) so its source text can be shipped into a
   * Web Worker created from a Blob, which also works when index.html is opened
   * straight from disk.
   *
   * Method: Wisdom Holman style map in heliocentric coordinates. Each step:
   *   kick h/2  (pull of the planets, plus the indirect term because the
   *              heliocentric frame accelerates with the Sun)
   *   drift h   (exact Kepler motion about the Sun, universal variables)
   *   kick h/2
   * Because the Kepler part is solved exactly, steps can be ~1/30 of the
   * shortest orbital period, many times longer than leapfrog would need.
   * The planets (Sun, Jupiter, Saturn) are integrated separately with Yoshida 4.
   *
   * Removal rules, both standing in for physics the swarm does not model:
   *   1  Mars crosser: perihelion inside Mars' orbit (1.666 AU). Mars would scatter it.
   *   2  Jupiter: inside a planet's Hill sphere, unbound, or beyond 30 AU.
   */
  function swarmCore() {
    const DEGR = Math.PI / 180;
    function stumpff(z) {
      if (z > 1e-4) { const q = Math.sqrt(z); return [(1 - Math.cos(q)) / z, (q - Math.sin(q)) / (q * q * q)]; }
      if (z < -1e-4) { const q = Math.sqrt(-z); return [(Math.cosh(q) - 1) / -z, (Math.sinh(q) - q) / (q * q * q)]; }
      return [0.5 - z / 24 + (z * z) / 720, 1 / 6 - z / 120 + (z * z) / 5040];
    }
    // Kepler drift on flat arrays at offset o. Elliptic orbits use the
    // eccentric anomaly form of the f and g functions (fast); anything else
    // falls back to universal variables. Returns false on failure.
    function drift(P, V, o, mu, dt) {
      const x = P[o], y = P[o + 1], z = P[o + 2], vx = V[o], vy = V[o + 1], vz = V[o + 2];
      const r0 = Math.sqrt(x * x + y * y + z * z), v2 = vx * vx + vy * vy + vz * vz, rv = x * vx + y * vy + z * vz;
      const sm = Math.sqrt(mu), alpha = 2 / r0 - v2 / mu;
      if (alpha > 1e-6) {
        const a = 1 / alpha, n = Math.sqrt(mu * alpha * alpha * alpha), sa = rv / Math.sqrt(mu * a), ca = 1 - r0 * alpha;
        const dM = n * dt;
        // solve dM = X - ca sin X + sa (1 - cos X) for X = change in eccentric anomaly
        let X = dM, okE = false;
        for (let it = 0; it < 30; it++) {
          const sX = Math.sin(X), cX = Math.cos(X);
          const F = X - ca * sX + sa * (1 - cX) - dM, dF = 1 - ca * cX + sa * sX;
          const d = F / dF; X -= d;
          if (Math.abs(d) < 1e-13) { okE = true; break; }
        }
        if (okE) {
          const sX = Math.sin(X), cX = Math.cos(X);
          const f = 1 - (a / r0) * (1 - cX), g = dt - (X - sX) / n;
          const nx = f * x + g * vx, ny = f * y + g * vy, nz = f * z + g * vz;
          const rn = Math.sqrt(nx * nx + ny * ny + nz * nz);
          const fd = (-Math.sqrt(mu * a) * sX) / (rn * r0), gd = 1 - (a / rn) * (1 - cX);
          P[o] = nx; P[o + 1] = ny; P[o + 2] = nz;
          V[o] = fd * x + gd * vx; V[o + 1] = fd * y + gd * vy; V[o + 2] = fd * z + gd * vz;
          return true;
        }
      }
      let chi = alpha > 0 ? sm * dt * alpha : (sm * dt) / r0, C = 0.5, S = 1 / 6, ok = false;
      for (let it = 0; it < 40; it++) {
        const zz = alpha * chi * chi; const cs = stumpff(zz); C = cs[0]; S = cs[1];
        const c2 = chi * chi, c3 = c2 * chi;
        const F = (rv / sm) * c2 * C + (1 - alpha * r0) * c3 * S + r0 * chi - sm * dt;
        const dF = (rv / sm) * chi * (1 - zz * S) + (1 - alpha * r0) * c2 * C + r0;
        const d = F / dF; chi -= d;
        if (Math.abs(d) < 1e-12 * Math.max(1, Math.abs(chi))) { ok = true; break; }
      }
      if (!ok || !isFinite(chi)) return false;
      const cs = stumpff(alpha * chi * chi); C = cs[0]; S = cs[1];
      const c2 = chi * chi, c3 = c2 * chi;
      const f = 1 - (c2 / r0) * C, g = dt - (c3 / sm) * S;
      const nx = f * x + g * vx, ny = f * y + g * vy, nz = f * z + g * vz;
      const rn = Math.sqrt(nx * nx + ny * ny + nz * nz);
      const fd = (sm / (rn * r0)) * (alpha * c3 * S - chi), gd = 1 - (c2 / rn) * C;
      P[o] = nx; P[o + 1] = ny; P[o + 2] = nz;
      V[o] = fd * x + gd * vx; V[o + 1] = fd * y + gd * vy; V[o + 2] = fd * z + gd * vz;
      return true;
    }
    function elToState(a, e, i, node, w, M, mu) {
      let E = M; for (let k = 0; k < 50; k++) { const d = (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E)); E -= d; if (Math.abs(d) < 1e-14) break; }
      const cE = Math.cos(E), sE = Math.sin(E), fac = Math.sqrt(1 - e * e);
      const xp = a * (cE - e), yp = a * fac * sE, n = Math.sqrt(mu / (a * a * a)), Ed = n / (1 - e * cE);
      const vxp = -a * sE * Ed, vyp = a * fac * cE * Ed;
      const cO = Math.cos(node), sO = Math.sin(node), ci = Math.cos(i), si = Math.sin(i), cw = Math.cos(w), sw = Math.sin(w);
      const R11 = cO * cw - sO * sw * ci, R12 = -cO * sw - sO * cw * ci, R21 = sO * cw + cO * sw * ci, R22 = -sO * sw + cO * cw * ci, R31 = sw * si, R32 = cw * si;
      return [R11 * xp + R12 * yp, R21 * xp + R22 * yp, R31 * xp + R32 * yp, R11 * vxp + R12 * vyp, R21 * vxp + R22 * vyp, R31 * vxp + R32 * vyp];
    }
    function rng(seed) { let t = seed >>> 0; return () => { t += 0x6D2B79F5; let r = Math.imul(t ^ (t >>> 15), 1 | t); r ^= r + Math.imul(r ^ (r >>> 7), 61 | r); return ((r ^ (r >>> 14)) >>> 0) / 4294967296; }; }

    const st = {};
    function init(cfg) {
      const mu = cfg.gmSun, np = cfg.planets.length;
      st.mu = mu; st.h = cfg.h || 36; st.t = 0; st.steps = 0; st.evals = 0;
      st.marsQ = cfg.marsQ ?? 1.666; st.removeMars = cfg.removeMarsCrossers !== false;
      // planets: barycentric N body (Sun first) for their own motion
      st.np = np; st.ids = cfg.planets.map((p) => p.id);
      const gm = [mu].concat(cfg.planets.map((p) => p.gm));
      st.pg = Float64Array.from(gm);
      st.pp = new Float64Array(3 * (np + 1)); st.pv = new Float64Array(3 * (np + 1)); st.pa = new Float64Array(3 * (np + 1));
      cfg.planets.forEach((p, j) => { for (let c = 0; c < 3; c++) { st.pp[3 * (j + 1) + c] = p.r[c]; st.pv[3 * (j + 1) + c] = p.v[c]; } });
      let M = 0; const R = [0, 0, 0], Vc = [0, 0, 0];
      for (let k = 0; k <= np; k++) { M += gm[k]; for (let c = 0; c < 3; c++) { R[c] += gm[k] * st.pp[3 * k + c]; Vc[c] += gm[k] * st.pv[3 * k + c]; } }
      for (let k = 0; k <= np; k++) for (let c = 0; c < 3; c++) { st.pp[3 * k + c] -= R[c] / M; st.pv[3 * k + c] -= Vc[c] / M; }
      st.paFresh = false;
      st.hill = cfg.planets.map((p) => { const a = Math.hypot(p.r[0], p.r[1], p.r[2]); return a * Math.cbrt(p.gm / (3 * mu)); });
      st.hp = new Float64Array(3 * np); helio();
      // particles
      const N = cfg.n, rand = rng(cfg.seed || 1);
      st.N = N; st.P = new Float64Array(3 * N); st.V = new Float64Array(3 * N);
      st.a0 = new Float32Array(N); st.e0 = new Float32Array(N);
      st.alive = new Uint8Array(N).fill(1); st.reason = new Uint8Array(N); st.removedAt = new Float32Array(N);
      st.maxE = new Float32Array(N);
      for (let i = 0; i < N; i++) {
        const a = cfg.aMin + (cfg.aMax - cfg.aMin) * rand(), e = (cfg.eMax ?? 0.1) * rand();
        const inc = (cfg.iMaxDeg ?? 5) * DEGR * rand();
        const s6 = elToState(a, e, inc, 2 * Math.PI * rand(), 2 * Math.PI * rand(), 2 * Math.PI * rand(), mu);
        for (let c = 0; c < 3; c++) { st.P[3 * i + c] = s6[c]; st.V[3 * i + c] = s6[3 + c]; }
        st.a0[i] = a; st.e0[i] = e; st.maxE[i] = e;
      }
      st.removedMars = 0; st.removedJup = 0;
    }
    function helio() { for (let j = 0; j < st.np; j++) for (let c = 0; c < 3; c++) st.hp[3 * j + c] = st.pp[3 * (j + 1) + c] - st.pp[c]; }
    function planetAcc() {
      const n = st.np + 1, p = st.pp, g = st.pg, a = st.pa; a.fill(0);
      for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
        const dx = p[3 * j] - p[3 * i], dy = p[3 * j + 1] - p[3 * i + 1], dz = p[3 * j + 2] - p[3 * i + 2];
        const r2 = dx * dx + dy * dy + dz * dz, inv = 1 / (r2 * Math.sqrt(r2));
        a[3 * i] += g[j] * inv * dx; a[3 * i + 1] += g[j] * inv * dy; a[3 * i + 2] += g[j] * inv * dz;
        a[3 * j] -= g[i] * inv * dx; a[3 * j + 1] -= g[i] * inv * dy; a[3 * j + 2] -= g[i] * inv * dz;
      }
    }
    const W1 = 1 / (2 - Math.cbrt(2)), W0 = -Math.cbrt(2) / (2 - Math.cbrt(2));
    function planetKdk(h) {
      const p = st.pp, v = st.pv, a = st.pa, n3 = p.length;
      if (!st.paFresh) { planetAcc(); st.paFresh = true; }
      for (let q = 0; q < n3; q++) { v[q] += 0.5 * h * a[q]; p[q] += h * v[q]; }
      planetAcc();
      for (let q = 0; q < n3; q++) v[q] += 0.5 * h * a[q];
    }
    function advancePlanets(h) {
      const sub = 4, hs = h / sub;
      for (let s = 0; s < sub; s++) { planetKdk(W1 * hs); planetKdk(W0 * hs); planetKdk(W1 * hs); }
      helio();
    }
    function remove(i, why) { st.alive[i] = 0; st.reason[i] = why; st.removedAt[i] = st.t / 365.25; if (why === 1) st.removedMars++; else st.removedJup++; }
    function kick(dt) {
      const P = st.P, V = st.V, hp = st.hp, g = st.pg, np = st.np, hill = st.hill;
      // indirect term is the same for every particle: the Sun's acceleration toward the planets
      let ix = 0, iy = 0, iz = 0;
      for (let j = 0; j < np; j++) {
        const x = hp[3 * j], y = hp[3 * j + 1], z = hp[3 * j + 2], r2 = x * x + y * y + z * z, inv = g[j + 1] / (r2 * Math.sqrt(r2));
        ix += inv * x; iy += inv * y; iz += inv * z;
      }
      for (let i = 0; i < st.N; i++) {
        if (!st.alive[i]) continue;
        const o = 3 * i, x = P[o], y = P[o + 1], z = P[o + 2];
        let ax = -ix, ay = -iy, az = -iz;
        for (let j = 0; j < np; j++) {
          const dx = hp[3 * j] - x, dy = hp[3 * j + 1] - y, dz = hp[3 * j + 2] - z;
          const r2 = dx * dx + dy * dy + dz * dz;
          if (r2 < hill[j] * hill[j]) { remove(i, 2); break; }
          const inv = g[j + 1] / (r2 * Math.sqrt(r2));
          ax += inv * dx; ay += inv * dy; az += inv * dz;
        }
        V[o] += dt * ax; V[o + 1] += dt * ay; V[o + 2] += dt * az;
      }
    }
    function check() {
      const P = st.P, V = st.V, mu = st.mu;
      for (let i = 0; i < st.N; i++) {
        if (!st.alive[i]) continue;
        const o = 3 * i, x = P[o], y = P[o + 1], z = P[o + 2], vx = V[o], vy = V[o + 1], vz = V[o + 2];
        const r = Math.sqrt(x * x + y * y + z * z), v2 = vx * vx + vy * vy + vz * vz, rv = x * vx + y * vy + z * vz;
        const a = 1 / (2 / r - v2 / mu);
        if (a <= 0 || r > 30) { remove(i, 2); continue; }
        const ex = (v2 / mu - 1 / r) * x - (rv / mu) * vx, ey = (v2 / mu - 1 / r) * y - (rv / mu) * vy, ez = (v2 / mu - 1 / r) * z - (rv / mu) * vz;
        const e = Math.sqrt(ex * ex + ey * ey + ez * ez);
        if (e > st.maxE[i]) st.maxE[i] = e;
        if (st.removeMars && a * (1 - e) < st.marsQ) remove(i, 1);
      }
    }
    function step() {
      const h = st.h;
      kick(0.5 * h);
      for (let i = 0; i < st.N; i++) if (st.alive[i] && !drift(st.P, st.V, 3 * i, st.mu, h)) remove(i, 2);
      advancePlanets(h);
      kick(0.5 * h);
      st.t += h; st.steps++;
      if (st.steps % 4 === 0) check();
    }
    function run(nSteps) { for (let s = 0; s < nSteps; s++) step(); }
    /** Current state for display. a and e are osculating; NaN for removed particles. */
    function snapshot() {
      const N = st.N, mu = st.mu, a = new Float32Array(N), e = new Float32Array(N), x = new Float32Array(N), y = new Float32Array(N);
      let alive = 0;
      for (let i = 0; i < N; i++) {
        const o = 3 * i; x[i] = st.P[o]; y[i] = st.P[o + 1];
        if (!st.alive[i]) { a[i] = NaN; e[i] = NaN; continue; }
        alive++;
        const px = st.P[o], py = st.P[o + 1], pz = st.P[o + 2], vx = st.V[o], vy = st.V[o + 1], vz = st.V[o + 2];
        const r = Math.sqrt(px * px + py * py + pz * pz), v2 = vx * vx + vy * vy + vz * vz, rv = px * vx + py * vy + pz * vz;
        a[i] = 1 / (2 / r - v2 / mu);
        const k1 = v2 / mu - 1 / r, k2 = rv / mu;
        e[i] = Math.hypot(k1 * px - k2 * vx, k1 * py - k2 * vy, k1 * pz - k2 * vz);
      }
      const planets = st.ids.map((id, j) => ({ id, x: st.hp[3 * j], y: st.hp[3 * j + 1] }));
      return { t: st.t, years: st.t / 365.25, steps: st.steps, n: N, alive, removedMars: st.removedMars, removedJup: st.removedJup,
        a, e, x, y, a0: st.a0.slice(), maxE: st.maxE.slice(), reason: st.reason.slice(), removedAt: st.removedAt.slice(), planets };
    }
    return { init, step, run, snapshot, state: st };
  }

  /** Worker source: the swarm kernel plus a small message loop. */
  function swarmWorkerSource() {
    const loop = function (core) {
      const S = core(); let running = false, untilYears = Infinity, lastPost = 0;
      const post = () => {
        const s = S.snapshot();
        self.postMessage(s, [s.a.buffer, s.e.buffer, s.x.buffer, s.y.buffer, s.a0.buffer, s.maxE.buffer, s.reason.buffer, s.removedAt.buffer]);
        lastPost = Date.now();
      };
      const tick = () => {
        if (!running) return;
        const t0 = Date.now();
        while (Date.now() - t0 < 60) { S.step(); if (S.state.t / 365.25 >= untilYears) { running = false; break; } }
        if (!running || Date.now() - lastPost > 250) post();
        if (running) setTimeout(tick, 0);
      };
      self.onmessage = (ev) => {
        const m = ev.data;
        if (m.cmd === 'init') { running = false; S.init(m.cfg); post(); }
        else if (m.cmd === 'run') { untilYears = m.untilYears ?? Infinity; if (!running) { running = true; tick(); } }
        else if (m.cmd === 'pause') { running = false; post(); }
      };
    };
    return '(' + loop.toString() + ')(' + swarmCore.toString() + ');';
  }
  /** Start the swarm in a Web Worker (Blob URL, so it works from file:// too). */
  function createSwarmWorker() {
    const url = URL.createObjectURL(new Blob([swarmWorkerSource()], { type: 'text/javascript' }));
    return new Worker(url);
  }
  /** Starting config for the asteroid belt: Jupiter and Saturn from the JPL J2000 states. */
  function asteroidBeltConfig({ n = 4000, aMin = 2.0, aMax = 4.1, eMax = 0.1, iMaxDeg = 5, h = 36, seed = 7, removeMarsCrossers = true } = {}) {
    const sun = DE421_J2000.sun;
    const planets = ['jupiter', 'saturn'].map((id) => ({ id, gm: DE421_J2000[id].gm,
      r: DE421_J2000[id].r.map((x, c) => x - sun.r[c]), v: DE421_J2000[id].v.map((x, c) => x - sun.v[c]) }));
    // The inner planets' mass is folded into the Sun, since the swarm does not model them.
    const gmSun = ['sun', 'mercury', 'venus', 'earth', 'moon', 'mars'].reduce((a, id) => a + DE421_J2000[id].gm, 0);
    return { gmSun, planets, n, aMin, aMax, eMax, iMaxDeg, h, seed, removeMarsCrossers };
  }
  /** Mean motion resonances with Jupiter in the belt: a = aJ * (q/p)^(2/3). */
  const KIRKWOOD = [[4, 1], [3, 1], [5, 2], [7, 3], [2, 1], [5, 3], [3, 2]].map(([p, q]) => ({ label: `${p}:${q}`, a: 5.2026 * Math.pow(q / p, 2 / 3) }));


  // ---------------------------------------------------------------- exoplanet systems (Step 5)
  // Planetary systems in the shape the Exoplanet Atlas stores them (systems.json):
  // star { mass_solar, ... }, planets [{ id, period_days, e, peri_deg, mass_earth, epoch? }].
  // Geometry follows the transit literature (Winn 2010): the observer lies in the
  // orbital plane along +y, so a planet transits when its true anomaly is 90 deg minus
  // its argument of periastron (angle from +x = 90 deg), and is eclipsed at 270 deg.
  // Orbits are coplanar and seen edge on, which is exact for transiting planets.
  const MEAN_ANOMALY_REF = { transit: 'conjunction', conjunction: 'conjunction', periastron: 'periastron' };

  /** Mean anomaly (deg) at the planet's reference event: inferior conjunction or periastron. */
  function referenceMeanAnomaly(e, omegaDeg, type) {
    if (MEAN_ANOMALY_REF[type] === 'periastron') return 0;
    const f = (90 - omegaDeg) * DEG;
    const E = 2 * Math.atan2(Math.sqrt(1 - e) * Math.sin(f / 2), Math.sqrt(1 + e) * Math.cos(f / 2));
    return (E - e * Math.sin(E)) / DEG;
  }
  /**
   * Mean anomaly (deg) of a planet at jd. With an epoch (a measured transit,
   * conjunction or periastron time, BJD) the phase is real; without one the planet
   * is placed at periastron at `fallbackJd`, and `known` is false.
   */
  function exoplanetMeanAnomaly(p, jd, fallbackJd) {
    if (p.epoch && isFinite(p.epoch.bjd)) {
      const M0 = referenceMeanAnomaly(p.e, p.peri_deg, p.epoch.type);
      return { M: M0 + (360 * (jd - p.epoch.bjd)) / p.period_days, known: true };
    }
    return { M: (360 * (jd - (fallbackJd ?? jd))) / p.period_days, known: false };
  }

  /**
   * Build an N body system for an exoplanet system at time jd (BJD).
   *   massScale       multiply every planet mass (for example 1 / sin i)
   *   massScales      per planet overrides, { id: factor }
   *   extra           extra planets: [{ id, name, mass_earth, a_au, e, peri_deg, M_deg }]
   *   fallbackJd      reference time for planets whose phase is not known
   */
  // Circumbinary planets: the starting period that gives each planet its measured mean period, found by
  // integrating a few orbits and scaling (twice); kept per system and mass setting
  const binaryTuneCache = new Map();
  function binaryTune(data, opts) {
    const key = data.id + '|' + (opts.massScale ?? 1) + '|' + JSON.stringify(opts.massScales || {}) + '|' + (opts.circular ? 'c' : '');
    if (binaryTuneCache.has(key)) return binaryTuneCache.get(key);
    const tune = {};
    data.planets.forEach((p) => { tune[p.id] = { pFactor: 1, dM: 0 }; });
    const pMax = Math.max(...data.planets.map((p) => p.period_days)), span = 8 * pMax;
    for (let it = 0; it < 3; it++) {
      const sys = buildExoplanetSystem(data, Object.assign({}, opts, { tune, extra: [], noBinaryTune: true }));
      const I = createIntegrator('dopri5', { rtol: 1e-10, hMax: data.binary.period_days / 20 });
      const ks = data.planets.map((p) => sys.index(p.id)), prev = ks.map(() => null), tot = ks.map(() => 0), step = data.binary.period_days / 10;
      for (let t = sys.t; t <= sys.t0 + span + 1e-9; t += step) {
        I.advanceTo(sys, t);
        ks.forEach((k, i) => {
          const q = sys.relCentral(k), ang = Math.atan2(q.r[1], q.r[0]);
          if (prev[i] != null) { let d = ang - prev[i]; if (d < -Math.PI) d += 2 * Math.PI; if (d > Math.PI) d -= 2 * Math.PI; tot[i] += d; }
          prev[i] = ang;
        });
      }
      let worst = 0;
      data.planets.forEach((p, i) => { const Pm = (sys.t - sys.t0) / (tot[i] / (2 * Math.PI)); tune[p.id].pFactor *= p.period_days / Pm; worst = Math.max(worst, Math.abs(Pm / p.period_days - 1)); });
      if (worst < 2e-4) break;
    }
    binaryTuneCache.set(key, tune);
    return tune;
  }

  function buildExoplanetSystem(data, opts = {}) {
    // Strongly interacting systems whose published phases only hold at the fit's own epoch (data.nbody_epoch_bjd,
    // for example nu Octantis's planet inside a binary): build there and integrate to the date asked for, rather
    // than winding each orbit forward as a lone ellipse, which in such systems puts the bodies in the wrong places
    const ep = data.nbody_epoch_bjd;
    if (ep && !opts._atEpoch && isFinite(opts.jd) && Math.abs(opts.jd - ep) > 1e-6) {
      const sys = buildExoplanetSystem(data, Object.assign({}, opts, { jd: ep, fallbackJd: opts.fallbackJd ?? ep, _atEpoch: true }));
      let pMin = Infinity; for (let k = 1; k < sys.n; k++) pMin = Math.min(pMin, sys.meta[k].periodDays || Infinity);
      createIntegrator('dopri5', { rtol: 1e-11, hMax: pMin / 20 }).advanceTo(sys, opts.jd);
      sys.t0 = sys.t;
      return sys;
    }
    return buildAt(data, opts);
  }

  function buildAt(data, { jd, massScale = 1, massScales = {}, extra = [], fallbackJd, tune = null, circular = false, noBinaryTune = false, orient = null } = {}) {
    if (data.binary && data.star2 && !tune && !noBinaryTune && !data.no_binary_tune) tune = binaryTune(data, { jd, massScale, massScales, fallbackJd, circular, orient });
    // orient (optional, for 3D views): measured sky inclinations and nodes, { binary: { inc_deg, node_deg },
    // planets: { id: { inc_deg, node_deg } } }, inc 90 = edge on. Each orbit is placed in a sky frame (x, y on the
    // sky, z toward the observer) and mapped to this engine's frame, where the observer is along +y and an edge on
    // orbit lies flat in x, y. Without orient every orbit is edge on and flat, exactly as before.
    const placed = (el, mu, o) => {
      if (!o) return elementsToState(el, mu);
      const st = elementsToState(Object.assign({}, el, { i: o.inc_deg, node: o.node_deg || 0 }), mu);
      // sky frame: x north, y east, z toward the observer (right-handed, so i < 90 runs counterclockwise from north
      // through east, the astronomers' convention). Engine frame: +y toward the observer, and the 3D view's
      // Earth camera shows +z up and +x to the left, so north goes to +z and east to +x, as on a real sky image
      return { r: [st.r[1], st.r[2], st.r[0]], v: [st.v[1], st.v[2], st.v[0]] };
    };
    const orientOf = (id) => (orient && orient.planets ? orient.planets[id] : null);
    const gmA = GM_SUN * data.star.mass_solar, gmEarth = DE421_J2000.earth.gm;
    const bodies = [{ id: 'star', name: data.star.name, type: 'star', gm: gmA, r: [0, 0, 0], v: [0, 0, 0], color: data.star.color, radiusKm: (data.star.radius_solar || 1) * 695700 }];
    // A circumbinary system (data.binary, data.star2): the second star on its orbit around the first, from the
    // binary's own period, eccentricity, periastron and epoch (a primary eclipse is a 'transit' of star B across
    // star A); both then shifted so their center of mass is at the origin, which the planets orbit
    const bin = data.binary && data.star2 ? data.binary : null;
    const gmB = bin ? GM_SUN * data.star2.mass_solar : 0, gmStar = gmA + gmB;
    if (bin) {
      const muB = gmA + gmB, Pb = bin.period_days, aB = Math.cbrt((muB * Pb * Pb) / (4 * Math.PI * Math.PI));
      const ph = exoplanetMeanAnomaly({ e: bin.e, peri_deg: bin.peri_deg, period_days: Pb, epoch: bin.epoch }, jd, fallbackJd);
      const el = { a: aB, e: bin.e, i: 0, node: 0, argPeri: bin.peri_deg, M: ph.M };
      const st = placed(el, muB, orient && orient.binary), fA = gmB / muB;
      bodies[0].r = st.r.map((x) => -fA * x); bodies[0].v = st.v.map((x) => -fA * x);
      bodies.push({ id: 'star-b', name: data.star2.name, type: 'star', gm: gmB, r: st.r.map((x) => (1 - fA) * x), v: st.v.map((x) => (1 - fA) * x),
        color: data.star2.color, radiusKm: (data.star2.radius_solar || 0.3) * 695700, elements: el, periodDays: Pb });
    }
    const phaseKnown = {};
    // (around a binary the pull is stronger than the two stars' combined mass alone would give: averaged over
    // their orbit they act like one mass plus a quadrupole, so a planet's mean motion is faster for its distance,
    // n^2 = mu/r^3 (1 + 3/4 eta (a_bin/r)^2 (1 + 3/2 e_bin^2)), eta = mA mB / M^2. Each planet starts at the size and
    // speed for its measured mean period in that averaged field; on a plain two body orbit it would start too
    // slow, sink inward and run percents fast)
    const quad = bin ? (r) => 0.75 * (gmA * gmB / (gmStar * gmStar)) * Math.pow(Math.cbrt((gmStar * bin.period_days ** 2) / (4 * Math.PI * Math.PI)) / r, 2) * (1 + 1.5 * bin.e * bin.e) : () => 0;
    for (const p of data.planets) {
      const gm = gmEarth * p.mass_earth * (massScales[p.id] ?? massScale);
      const t = (tune && tune[p.id]) || { pFactor: 1, dM: 0 };
      const mu = gmStar + gm, P = p.period_days * t.pFactor;
      let a = Math.cbrt((mu * P * P) / (4 * Math.PI * Math.PI));
      if (bin) for (let it = 0; it < 20; it++) a = Math.cbrt((mu * (1 + quad(a)) * P * P) / (4 * Math.PI * Math.PI));
      const ph = exoplanetMeanAnomaly(p, jd, fallbackJd);
      phaseKnown[p.id] = ph.known;
      // (a retrograde planet, flat: run the other way round, i = 180, with its node turned 180 too, as in the coplanar
      // retrograde solutions it comes from, where the planet's ascending node is the stars' descending node; without
      // that its periastron and phase would be measured from the wrong side and the planet put on the wrong side of the star)
      const el = { a, e: circular ? 0 : p.e, i: p.retrograde ? 180 : 0, node: p.retrograde ? 180 : 0, argPeri: p.peri_deg, M: ph.M + t.dM };
      const st = placed(el, mu * (bin ? 1 + quad(a) : 1), orientOf(p.id));
      bodies.push({ id: p.id, name: p.name, type: 'planet', gm, r: st.r, v: st.v, elements: el, radiusKm: (p.radius_earth || 1) * 6371, periodDays: P });
    }
    // A stellar companion the planets don't orbit (data.companion: planets around star A, a second star on a wider
    // orbit around them all, like nu Octantis). Its orbit is placed around star A; it goes after the planets, so
    // everything that counts planets from the stars keeps working, and is marked as a star.
    const comp = data.companion && !bin ? data.companion : null;
    if (comp) {
      const gmC = GM_SUN * comp.mass_solar, muC = gmStar + gmC;
      const ph = exoplanetMeanAnomaly(comp, jd, fallbackJd);
      const el = { a: comp.a_au, e: comp.e, i: 0, node: 0, argPeri: comp.peri_deg, M: ph.M };
      const st = placed(el, muC, orient && orient.companion);
      bodies.push({ id: comp.id || 'companion', name: comp.name, type: 'star', gm: gmC, r: st.r, v: st.v, elements: el,
        color: comp.color, radiusKm: (comp.radius_solar || 0.01) * 695700, periodDays: comp.period_days, companion: true });
      phaseKnown[comp.id || 'companion'] = ph.known;
    }
    for (const x of extra) {
      const gm = gmEarth * x.mass_earth, mu = gmStar + gm;
      const el = { a: x.a_au, e: x.e || 0, i: 0, node: 0, argPeri: x.peri_deg || 0, M: x.M_deg || 0 };
      const st = elementsToState(el, mu);
      bodies.push({ id: x.id, name: x.name || 'Test planet', type: 'planet', gm, r: st.r, v: st.v, elements: el, radiusKm: (x.radius_earth || 1) * 6371,
        periodDays: 2 * Math.PI * Math.sqrt(x.a_au ** 3 / mu), extra: true });
      phaseKnown[x.id] = false;
    }
    const sys = new System(bodies, jd).toBarycentric();
    bodies.forEach((b, k) => { sys.meta[k].periodDays = b.periodDays; sys.meta[k].extra = !!b.extra; sys.meta[k].companion = !!b.companion; });
    sys.nStars = bin ? 2 : 1;
    sys.companionIndex = comp ? bodies.findIndex((b) => b.companion) : -1;
    sys.centralMu = bin ? (k) => (k < 2 ? gmA + gmB : gmStar + sys.gm[k]) : (k) => sys.gm[0] + sys.gm[k];
    // (for drawing a circumbinary planet's orbit of the moment: the averaged pull of the pair at its distance, so the
    // ellipse doesn't breathe with every turn of the stars)
    if (bin) sys.drawMu = (k) => sys.centralMu(k) * (1 + quad(Math.hypot(...sys.relCentral(k).r)));
    sys.phaseKnown = phaseKnown;
    sys.label = data.name;
    return sys;
  }


  /**
   * Tune a system's starting orbits so the N body model reproduces what was
   * observed: each planet's average (mean) period and its reference transit or
   * conjunction time. In a tightly packed system like TRAPPIST-1 the planets'
   * instantaneous (osculating) periods differ from their long run averages, so
   * starting them on the published average periods makes the model drift by hours.
   * This adjusts each planet's starting period and phase, reruns, and repeats.
   * Returns a `tune` object for buildExoplanetSystem plus how well it converged.
   */
  function calibrateExoplanetSystem(data, { jd, until, iterations = 8, circular = false } = {}) {
    const tune = {};
    data.planets.forEach((p) => { tune[p.id] = { pFactor: 1, dM: 0 }; });
    const usable = data.planets.filter((p) => p.epoch && isFinite(p.epoch.bjd));
    let worst = Infinity;
    for (let it = 0; it < iterations; it++) {
      const sys = buildExoplanetSystem(data, { jd, tune, circular });
      const tr = findTransits(sys, until);
      worst = 0;
      for (const p of usable) {
        const times = tr[p.id]; if (!times || times.length < 3) continue;
        const fit = linearEphemeris(times, p.period_days);
        tune[p.id].pFactor *= p.period_days / fit.P;
        // transit closest to the reference time, and how far it is from it
        const near = times.reduce((a, b) => (Math.abs(b - p.epoch.bjd) < Math.abs(a - p.epoch.bjd) ? b : a));
        const off = near - p.epoch.bjd;
        tune[p.id].dM += (360 * off) / p.period_days;
        worst = Math.max(worst, Math.abs(off) * 1440, Math.abs(fit.P - p.period_days) * 1440);
      }
      if (worst < 0.05) break;
    }
    return { tune, residualMinutes: worst };
  }


  /**
   * Fit a system's starting periods and phases to measured transit times with
   * damped Gauss Newton (Levenberg Marquardt), starting from calibrateExoplanetSystem.
   * observed: [{ id, bjd }]. Eccentricities and masses are kept as given.
   * Returns { tune, rmsMinutes, residuals: [{ id, bjd, minutes }] }.
   */
  function fitTransitTimes(data, { jd, until, observed, iterations = 8 } = {}) {
    const ids = data.planets.map((p) => p.id);
    const model = (tune) => {
      const tr = findTransits(buildExoplanetSystem(data, { jd, tune }), until);
      return observed.map((o) => {
        const L = tr[o.id]; if (!L || !L.length) return 1e4;
        const b = L.reduce((a, c) => (Math.abs(c - o.bjd) < Math.abs(a - o.bjd) ? c : a));
        return (b - o.bjd) * 1440;
      });
    };
    const rms = (r) => Math.sqrt(r.reduce((a, b) => a + b * b, 0) / r.length);
    let tune = calibrateExoplanetSystem(data, { jd, until }).tune;
    let r = model(tune), lam = 1e-2;
    const params = [];
    ids.forEach((id) => { if (observed.some((o) => o.id === id)) { params.push([id, 'pFactor', 1e-6]); params.push([id, 'dM', 0.05]); } });
    for (let it = 0; it < iterations; it++) {
      const J = params.map(([id, k, h]) => { const t2 = JSON.parse(JSON.stringify(tune)); t2[id][k] += h; const r2 = model(t2); return r2.map((x, i) => (x - r[i]) / h); });
      const n = params.length;
      const A = Array.from({ length: n }, (_, a) => Array.from({ length: n }, (_, b) => J[a].reduce((sum, x, i) => sum + x * J[b][i], 0)));
      const g = J.map((col) => -col.reduce((sum, x, i) => sum + x * r[i], 0));
      let improved = false;
      for (let tries = 0; tries < 5 && !improved; tries++) {
        const M = A.map((row, i) => row.map((v, j) => (i === j ? v * (1 + lam) + 1e-12 : v)).concat([g[i]]));
        for (let c = 0; c < n; c++) {
          let piv = c; for (let q = c + 1; q < n; q++) if (Math.abs(M[q][c]) > Math.abs(M[piv][c])) piv = q;
          [M[c], M[piv]] = [M[piv], M[c]];
          for (let q = 0; q < n; q++) if (q !== c) { const f = M[q][c] / M[c][c]; for (let k = c; k <= n; k++) M[q][k] -= f * M[c][k]; }
        }
        const t2 = JSON.parse(JSON.stringify(tune));
        params.forEach(([id, k], i) => { t2[id][k] += M[i][n] / M[i][i]; });
        const r2 = model(t2);
        if (rms(r2) < rms(r)) { const gain = 1 - rms(r2) / rms(r); tune = t2; r = r2; lam = Math.max(1e-6, lam / 5); improved = gain > 0.01 ? true : 'small'; } else lam *= 10;
      }
      if (!improved || improved === 'small' || rms(r) < 0.01) break;
    }
    return { tune, rmsMinutes: rms(r), residuals: observed.map((o, i) => ({ id: o.id, bjd: o.bjd, minutes: r[i] })) };
  }

  /** Stellar radial velocity semi amplitude (m/s) for one planet, seen edge on. */
  function rvSemiAmplitude(gmStar, gmPlanet, periodDays, e = 0) {
    const mu = gmStar + gmPlanet, a = Math.cbrt((mu * periodDays * periodDays) / (4 * Math.PI * Math.PI));
    const vRel = (2 * Math.PI * a) / periodDays / Math.sqrt(1 - e * e);
    return (gmPlanet / mu) * vRel * AU_KM * 1000 / 86400;
  }

  /** Line of sight velocity of the star, m/s, positive when moving away from the observer. */
  function stellarRadialVelocity(sys) { return -sys.vel[1] * AU_KM * 1000 / 86400; }

  /** Pick an integrator suited to the system: adaptive for very eccentric orbits, else Yoshida. */
  function exoIntegrator(sys, stepFrac = 1 / 60) {
    let pMin = Infinity, eMax = 0;
    for (let k = 1; k < sys.n; k++) { pMin = Math.min(pMin, sys.meta[k].periodDays); eMax = Math.max(eMax, sys.meta[k].elements.e); }
    if (eMax > 0.3) return { integ: createIntegrator('dopri5', { rtol: 1e-11, hMax: pMin / 20 }), dt: pMin * stepFrac };
    return { integ: createIntegrator('yoshida4', { dt: pMin * stepFrac }), dt: pMin * stepFrac };
  }

  /**
   * Radial velocity curve of the star: { t: [BJD], rv: [m/s] } with n samples
   * spanning `days` from the system's current time.
   */
  function radialVelocityCurve(sys, days, n = 1500) {
    const { integ } = exoIntegrator(sys, 1 / 200);
    // (around two stars, also the line of sight velocity of their center of mass: the planets' pull alone, without
    // the stars' swing around each other)
    const t = [], rv = [], t0 = sys.t, rvc = (sys.nStars || 1) > 1 ? [] : null;
    for (let i = 0; i <= n; i++) {
      const target = t0 + (days * i) / n;
      integ.advanceTo(sys, target);
      if (sys.t !== target) createIntegrator('dopri5', { rtol: 1e-11 }).advanceTo(sys, target);
      t.push(sys.t); rv.push(stellarRadialVelocity(sys));
      if (rvc) { let g = 0, v = 0; for (let j = 0; j < sys.nStars; j++) { g += sys.gm[j]; v += sys.gm[j] * sys.vel[3 * j + 1]; } rvc.push(-(v / g) * AU_KM * 1000 / 86400); }
    }
    return rvc ? { t, rv, rvCenter: rvc } : { t, rv };
  }

  /**
   * Mid transit times of every planet between now and `untilJd`. The observer is
   * along +y; a transit is the moment the planet's position relative to the star
   * crosses x = 0 while in front (y > 0). Each crossing is located by cubic
   * Hermite interpolation of x(t) from positions and velocities at both ends of the
   * step. The default step, 1/320 of the shortest period, keeps the integration's own
   * timing error to seconds over hundreds of orbits (at 1/80 it reaches 25 minutes
   * over 500 days of TRAPPIST-1, which is why the step is this small).
   */
  function findTransits(sys, untilJd, { stepFrac = 1 / 320 } = {}) {
    const { integ, dt } = exoIntegrator(sys, stepFrac);
    const out = {}, prev = {};
    const rel = (k) => ({ x: sys.pos[3 * k] - sys.pos[0], y: sys.pos[3 * k + 1] - sys.pos[1], vx: sys.vel[3 * k] - sys.vel[0] });
    const k0 = sys.nStars || 1;   // (planets only: for a circumbinary planet, its transits across star A)
    const isPlanet = (k) => sys.meta[k].type !== 'star';   // (a stellar companion doesn't transit here)
    for (let k = k0; k < sys.n; k++) { if (!isPlanet(k)) continue; out[sys.meta[k].id] = []; prev[k] = rel(k); }
    let tPrev = sys.t;
    while (sys.t < untilJd) {
      const target = Math.min(untilJd, tPrev + dt);
      integ.advanceTo(sys, target);
      if (sys.t < target - 1e-12) createIntegrator('dopri5', { rtol: 1e-12 }).advanceTo(sys, target);
      const h = sys.t - tPrev;
      for (let k = k0; k < sys.n; k++) {
        if (!isPlanet(k)) continue;
        const a = prev[k], b = rel(k);
        if (a.x > 0 && b.x <= 0 && a.y > 0 && b.y > 0) {
          // Hermite cubic for x(s), s in [0, 1], with slopes vx * h; Newton from the linear guess
          let s = a.x / (a.x - b.x);
          for (let it = 0; it < 20; it++) {
            const s2 = s * s, s3 = s2 * s;
            const X = (2 * s3 - 3 * s2 + 1) * a.x + (s3 - 2 * s2 + s) * h * a.vx + (-2 * s3 + 3 * s2) * b.x + (s3 - s2) * h * b.vx;
            const dX = (6 * s2 - 6 * s) * a.x + (3 * s2 - 4 * s + 1) * h * a.vx + (-6 * s2 + 6 * s) * b.x + (3 * s2 - 2 * s) * h * b.vx;
            const d = X / dX; s -= d; if (Math.abs(d) < 1e-14) break;
          }
          out[sys.meta[k].id].push(tPrev + Math.min(1, Math.max(0, s)) * h);
        }
        prev[k] = b;
      }
      tPrev = sys.t;
    }
    return out;
  }

  /**
   * Every conjunction of every planet with every star between now and `untilJd` (either direction in
   * time), with its impact parameter: how far, in that star's radii, the planet passes from the star's
   * center as seen by the observer (along +y). A conjunction is a transit when the planet's disk touches
   * the star's (b < 1 + Rp/R*). For 3D systems built with `orient`; in the flat default every planet
   * would pass dead center. Returns { events: [{ id, star, t, b, transit }], radiusAU: [per star] }.
   */
  function transitGeometry(sys, untilJd, { stepFrac = 1 / 160, onProgress } = {}) {
    const ns = sys.nStars || 1, KM = AU_KM;
    let pMin = Infinity;
    for (let k = 1; k < sys.n; k++) pMin = Math.min(pMin, sys.meta[k].periodDays || Infinity);
    const integ = createIntegrator('dopri5', { rtol: 1e-10, hMax: pMin / 20 });
    const dir = untilJd >= sys.t ? 1 : -1, dt = dir * pMin * stepFrac;
    const radiusAU = []; for (let j = 0; j < ns; j++) radiusAU.push((sys.meta[j].radiusKm || 695700) / KM);
    const rel = (k, j) => [0, 1, 2].map((c) => sys.pos[3 * k + c] - sys.pos[3 * j + c]);
    const events = [], prev = {};
    const planets = []; for (let k = ns; k < sys.n; k++) if (sys.meta[k].type !== 'star') planets.push(k);
    for (const k of planets) for (let j = 0; j < ns; j++) prev[k + ':' + j] = rel(k, j);
    const t0 = sys.t, span = untilJd - t0;
    let tPrev = sys.t, count = 0;
    while (dir * (untilJd - sys.t) > 1e-9) {
      const target = dir > 0 ? Math.min(untilJd, tPrev + dt) : Math.max(untilJd, tPrev + dt);
      integ.advanceTo(sys, target);
      for (const k of planets) {
        const rp = (sys.meta[k].radiusKm || 0) / KM;
        for (let j = 0; j < ns; j++) {
          const key = k + ':' + j, a = prev[key], b = rel(k, j);
          if (a[1] > 0 && b[1] > 0 && (a[0] > 0) !== (b[0] > 0)) {
            const f = a[0] / (a[0] - b[0]);                       // linear in the step: x = 0
            const z = a[2] + f * (b[2] - a[2]);
            const imp = Math.abs(z) / radiusAU[j];
            events.push({ id: sys.meta[k].id, star: j, t: tPrev + f * (sys.t - tPrev), b: imp, transit: Math.abs(z) < radiusAU[j] + rp });
          }
          prev[key] = b;
        }
      }
      tPrev = sys.t;
      if (onProgress && ++count % 2000 === 0) onProgress(Math.min(1, (sys.t - t0) / span));
    }
    events.sort((x, y) => x.t - y.t);
    return { events, radiusAU };
  }

  /** Least squares linear ephemeris t = t0 + n P through transit times; returns residuals in minutes. */
  function linearEphemeris(times, periodGuess) {
    if (times.length < 2) return { t0: times[0], P: periodGuess, n: times.map(() => 0), oc: times.map(() => 0) };
    const n = times.map((t) => Math.round((t - times[0]) / periodGuess));
    const N = n.length, mn = n.reduce((a, b) => a + b) / N, mt = times.reduce((a, b) => a + b) / N;
    let sxy = 0, sxx = 0; for (let i = 0; i < N; i++) { sxy += (n[i] - mn) * (times[i] - mt); sxx += (n[i] - mn) ** 2; }
    const P = sxy / sxx, t0 = mt - P * mn;
    return { t0, P, n, oc: times.map((t, i) => (t - (t0 + n[i] * P)) * 1440) };
  }

  /**
   * Stability test: integrate a system and a twin nudged by 1e-9 AU, and watch for
   * close encounters, ejections, orbit crossing, and exponential divergence of the
   * twins (chaos). `onProgress(fraction)` is called along the way.
   * Returns { verdict, reason, years, steps, maxE, minHillSep, divergence: { t, log10d }, lyapunovYears }.
   */
  function stabilityTest(sys, { orbits = 1000, maxSteps = 3e6, samples = 300, onProgress } = {}) {
    const k0 = sys.nStars || 1, ids = sys.meta.slice(k0).map((m) => m.id);
    let pMin = Infinity, pMax = 0, eMax = 0;
    for (let k = 1; k < sys.n; k++) { pMin = Math.min(pMin, sys.meta[k].periodDays); eMax = Math.max(eMax, sys.meta[k].elements.e); if (k >= k0) pMax = Math.max(pMax, sys.meta[k].periodDays); }
    const twin = sys.clone(); twin.pos[3 * k0] += 1e-9;
    // (around a binary: adaptive steps, which close in at the stars' periastron; a fixed step of a fortieth of their
    // orbit there adds eccentricity the planets don't have)
    const pick = () => (eMax > 0.3 || k0 > 1
      ? createIntegrator('dopri5', { rtol: k0 > 1 ? 1e-9 : 1e-11, hMax: pMin / 20 })
      : createIntegrator('yoshida4', { dt: pMin / 40 }));
    const I1 = pick(), I2 = pick();
    const stepDays = eMax > 0.3 ? pMin / 40 : pMin / 40;
    const span = Math.min(orbits * pMax, maxSteps * stepDays);
    const t0 = sys.t, out = { maxE: {}, minHillSep: Infinity, divergence: { t: [], log10d: [] }, closest: null };
    ids.forEach((id) => { out.maxE[id] = 0; });
    const aInit = sys.meta.map((m) => (m.elements ? m.elements.a : 0));
    let verdict = 'stable', reason = '';
    for (let s = 1; s <= samples && verdict === 'stable'; s++) {
      const target = t0 + (span * s) / samples;
      I1.advanceTo(sys, target); I2.advanceTo(twin, target);
      // orbital state of every planet
      const els = [];
      for (let k = k0; k < sys.n; k++) {
        const { r, v } = sys.relCentral(k);
        const R = Math.hypot(...r), v2 = v[0] ** 2 + v[1] ** 2 + v[2] ** 2, a = 1 / (2 / R - v2 / sys.centralMu(k));
        if (!(a > 0) || R > 50 * aInit[k]) { verdict = 'unstable'; reason = `${sys.meta[k].name} was ejected`; break; }
        const e = stateToElements(r, v, sys.centralMu(k)).e;
        out.maxE[sys.meta[k].id] = Math.max(out.maxE[sys.meta[k].id], e);
        els.push({ k, a, e, R });
        for (let j = 0; j < k0 && verdict === 'stable'; j++) {   // (into a star: each star, for a circumbinary planet)
          if (Math.hypot(...sys.relPos(k, j)) < 1.2 * (sys.meta[j].radiusKm / AU_KM)) { verdict = 'unstable'; reason = `${sys.meta[k].name} fell into ${k0 > 1 ? sys.meta[j].name : 'the star'}`; }
        }
        if (verdict !== 'stable') break;
      }
      if (verdict !== 'stable') break;
      // closest approach between planet pairs, in mutual Hill radii
      for (let i = 0; i < els.length; i++) for (let j = i + 1; j < els.length; j++) {
        const A = els[i], B = els[j];
        const d = Math.hypot(...[0, 1, 2].map((c) => sys.pos[3 * A.k + c] - sys.pos[3 * B.k + c]));
        const rH = ((A.a + B.a) / 2) * Math.cbrt((sys.gm[A.k] + sys.gm[B.k]) / (3 * sys.gmStars()));
        const ratio = d / rH;
        if (ratio < out.minHillSep) { out.minHillSep = ratio; out.closest = [sys.meta[A.k].name, sys.meta[B.k].name]; }
        if (ratio < 1) { verdict = 'unstable'; reason = `${sys.meta[A.k].name} and ${sys.meta[B.k].name} came within one mutual Hill radius`; }
        // orbits crossing: one planet's periastron inside the other's apoastron while they started apart
        const inner = A.a < B.a ? A : B, outer = A.a < B.a ? B : A;
        if (inner.a * (1 + inner.e) > outer.a * (1 - outer.e) && aInit[inner.k] * (1 + sys.meta[inner.k].elements.e) < aInit[outer.k] * (1 - sys.meta[outer.k].elements.e)) {
          verdict = 'unstable'; reason = `the orbits of ${sys.meta[inner.k].name} and ${sys.meta[outer.k].name} now cross`;
        }
      }
      // divergence of the twins
      let d2 = 0; for (let q = 3 * k0; q < 3 * sys.n; q++) { const dd = sys.pos[q] - twin.pos[q]; d2 += dd * dd; }
      out.divergence.t.push((sys.t - t0) / 365.25); out.divergence.log10d.push(Math.log10(Math.sqrt(d2) || 1e-20));
      if (onProgress) onProgress(s / samples);
    }
    // Chaos. In regular (quasi periodic) motion two nearby copies drift apart roughly in
    // proportion to time, because their periods differ slightly: doubling the time
    // multiplies the gap by about 2. In chaotic motion the gap grows exponentially. So look
    // for any stretch where the gap grew more than 30 fold while the time only doubled,
    // ignoring the end once the gap is orbit sized and can't grow further.
    const L = out.divergence.log10d, T = out.divergence.t, m = L.length;
    let lyapunovYears = null;
    if (verdict === 'stable' && m > 10) {
      let worst = 0, jBest = -1, iBest = -1;
      for (let i = 0, j = 0; i < m; i++) {
        while (j < m && T[j] < 2 * T[i]) j++;
        if (j >= m) break;
        if (L[i] > -2.5) break;                       // already saturated
        const grow = L[j] - L[i];
        if (grow > worst) { worst = grow; iBest = i; jBest = j; }
      }
      if (worst > 1.5) {
        // exponential rate from the steepest unsaturated stretch
        const slope = (L[jBest] - L[iBest]) / (T[jBest] - T[iBest]);   // decades per year
        lyapunovYears = slope > 0 ? 1 / (slope * Math.LN10) : null;
        verdict = 'chaotic'; reason = 'two copies started 150 m apart diverged exponentially';
      }
    }
    return Object.assign(out, { verdict, reason, years: (sys.t - t0) / 365.25, spanRequestedYears: span / 365.25, steps: sys.steps, lyapunovYears, minHillSep: isFinite(out.minHillSep) ? out.minHillSep : null });
  }

  // ---------------------------------------------------------------- validation
  /**
   * Distance (km) between each body in `sys` and a reference ephemeris at
   * sample i. `ref` exposes meta.bodies and position(id, i) in barycentric AU.
   */
  function residualsKm(sys, ref, i) {
    const out = {};
    for (const id of ref.meta.bodies) {
      const k = sys.index(id); if (k < 0) continue;
      const p = ref.position(id, i);
      out[id] = Math.hypot(sys.pos[3 * k] - p[0], sys.pos[3 * k + 1] - p[1], sys.pos[3 * k + 2] - p[2]) * AU_KM;
    }
    return out;
  }

  /**
   * Measure a planet's perihelion precession in arcseconds per century by
   * fitting a straight line to its osculating longitude of perihelion.
   *   twoBody: true keeps only the star and that planet, which isolates GR
   */
  function perihelionPrecession({ id = 'mercury', years = 100, gr = true, twoBody = false, dt = 0.05, samples = 400 } = {}) {
    let sys = buildSolarSystem({ gr });
    if (twoBody) {
      const k = sys.index(id);
      const pick = (arr, w) => [0, k].flatMap((j) => Array.from(arr.slice(w * j, w * j + w)));
      const bodies = [0, k].map((j, q) => ({ id: sys.meta[j].id, name: sys.meta[j].name, gm: sys.gm[j],
        r: pick(sys.pos, 3).slice(3 * q, 3 * q + 3), v: pick(sys.vel, 3).slice(3 * q, 3 * q + 3), elements: sys.meta[j].elements }));
      const two = new System(bodies, sys.t0).toBarycentric();
      two.gr = gr; two.centralMu = (j) => two.gm[0] + two.gm[j];
      sys = two;
    }
    const k = sys.index(id);
    const integ = createIntegrator('yoshida4', { dt });
    const T = years * 365.25, xs = [], ys = [];
    let prev = null, unwrap = 0;
    for (let s = 0; s <= samples; s++) {
      integ.advanceTo(sys, sys.t0 + (T * s) / samples);
      const r = sys.relPos(k, 0), v = [0, 1, 2].map((c) => sys.vel[3 * k + c] - sys.vel[c]);
      let w = stateToElements(r, v, sys.centralMu(k)).varpi;
      if (prev !== null) { if (w - prev > 180) unwrap -= 360; if (w - prev < -180) unwrap += 360; }
      prev = w; xs.push((sys.t - sys.t0) / 36525); ys.push((w + unwrap) * 3600);
    }
    // least squares slope, arcsec per century
    const n = xs.length, mx = xs.reduce((a, b) => a + b) / n, my = ys.reduce((a, b) => a + b) / n;
    let sxy = 0, sxx = 0; for (let q = 0; q < n; q++) { sxy += (xs[q] - mx) * (ys[q] - my); sxx += (xs[q] - mx) ** 2; }
    return { arcsecPerCentury: sxy / sxx, t: xs, varpiArcsec: ys };
  }

  // ---------------------------------------------------------------- time
  /** Julian Date to calendar (proleptic Gregorian after 1582, Julian before). */
  function jdToCalendar(jd) {
    const Z = Math.floor(jd + 0.5), F = jd + 0.5 - Z;
    let A = Z;
    if (Z >= 2299161) { const al = Math.floor((Z - 1867216.25) / 36524.25); A = Z + 1 + al - Math.floor(al / 4); }
    const B = A + 1524, C = Math.floor((B - 122.1) / 365.25), D = Math.floor(365.25 * C), E = Math.floor((B - D) / 30.6001);
    const day = B - D - Math.floor(30.6001 * E) + F;
    const month = E < 14 ? E - 1 : E - 13;
    const year = month > 2 ? C - 4716 : C - 4715;
    return { year, month, day: Math.floor(day), hours: (day % 1) * 24 };
  }
  function formatJd(jd) {
    const c = jdToCalendar(jd);
    const mm = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'][c.month - 1];
    const y = c.year <= 0 ? (1 - c.year) + ' BC' : String(c.year);
    return `${c.day} ${mm} ${y}`;
  }

  return {
    VERSION, K_GAUSS, GM_SUN, AU_KM, J2000, DEG, C_AU_DAY, DE421_J2000,
    solveKepler, elementsToState, stateToElements, propagateKepler, gmFromKm,
    residualsKm, perihelionPrecession, SCENARIOS,
    stumpff, keplerStep, solveODE, CR3BP, lambert, ephemerisTable, porkchop, launchWindows, patchedConicTrajectory, flybyHyperbola, findSkyEvents, testParticleForce, integrateTestParticle, chebFitAdaptive, nearestRatio, laplaceRelation, meanLongitudes,
    swarmCore, swarmWorkerSource, createSwarmWorker, asteroidBeltConfig, KIRKWOOD,
    referenceMeanAnomaly, exoplanetMeanAnomaly, buildExoplanetSystem, calibrateExoplanetSystem, fitTransitTimes, rvSemiAmplitude, stellarRadialVelocity,
    radialVelocityCurve, findTransits, transitGeometry, linearEphemeris, stabilityTest,
    System, Diagnostics, createIntegrator, INTEGRATORS,
    buildSolarSystem, buildTrappist1, PRESETS, PLANET_ELEMENTS, TRAPPIST,
    keplerDrift, jdToCalendar, formatJd,
  };
});
