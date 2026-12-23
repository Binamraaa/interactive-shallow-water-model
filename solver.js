// The shallow water solver used by the page. shallow_water_model.py is the reference:
// tests/test_model.py runs both on the same settings and compares the numbers.
//
// Row 0 is the NORTH edge and rows count southward, so positive V flows SOUTH and the
// Coriolis parameter here is minus the usual f = 2*Omega*sin(latitude).
// Grids are flat arrays, row by row: H is n x n, U is n x (n+1), V is (n+1) x n.
(function (root) {
    const EARTH_OMEGA = 7.2921e-5;  // rad/s
    const METERS_PER_DEGREE = 110e3;
    const WIND = 1e-8;              // m/s2

    const minusF = (latitude) => -2 * EARTH_OMEGA * Math.sin(latitude * Math.PI / 180);

    function coriolisRows(p) {
        const n = p.ncol;
        const middle = minusF(p.meanLatitude);
        const poleward = p.meanLatitude >= 0 ? -1 : 1;
        return Float64Array.from({ length: n }, (_, row) => {
            const south = row - (n - 1) / 2;
            if (p.rotationScheme === 'Uniform') return middle;
            if (p.rotationScheme === 'PlusMinus') return middle * (1 + poleward * p.betaFactor * south / (n / 2));
            if (p.rotationScheme === 'WithLatitude') {
                return minusF(Math.max(-90, Math.min(90, p.meanLatitude - south * p.dX / METERS_PER_DEGREE)));
            }
            return 0;
        });
    }

    function windRows(p) {
        return Float64Array.from({ length: p.ncol }, (_, row) => {
            if (p.windScheme === 'Curled') return WIND * Math.sin((row + 0.5) / p.ncol * 2 * Math.PI);
            return p.windScheme === 'Uniform' ? WIND : 0;
        });
    }

    // The same 'random' numbers every time, so a shared link shows everyone the same water.
    function repeatableRandom(seed) {
        return () => {
            seed = (seed + 0x6D2B79F5) | 0;
            let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
            t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
            return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
        };
    }

    // Longest stable RK4 step (s): the fastest frequency times dT must stay below 2*sqrt(2).
    function maxStableStep(p) {
        const wave = 8 * p.G * p.HBackground / p.dX ** 2;
        const f = coriolisRows(p).reduce((largest, value) => Math.max(largest, Math.abs(value)), 0);
        return Math.sqrt(8) / (Math.sqrt(wave + f ** 2) + p.dragConst);
    }

    const makeState = (n) => ({
        U: new Float64Array(n * (n + 1)), V: new Float64Array((n + 1) * n), H: new Float64Array(n * n),
    });

    class Model {
        constructor(params) {
            this.n = params.ncol;
            const n = this.n;
            this.state = makeState(n);
            this.stage = makeState(n);
            this.slopes = [0, 1, 2, 3].map(() => makeState(n));
            this.fU = new Float64Array(n * n);
            this.fV = new Float64Array(n * n);
            this.setParams(params);
            this.start();
        }

        // Safe while running for everything except the grid size.
        setParams(params) {
            if (params.ncol !== this.n) throw new Error('Make a new Model to change the grid size.');
            this.params = { ...params };
            this.coriolis = coriolisRows(params);
            this.wind = windRows(params);
            this.applyWalls(this.state);
        }

        start() {
            const { n, state: { U, V, H } } = this;
            U.fill(0); V.fill(0); H.fill(0);
            const middle = Math.floor(n / 2);
            const sigma = Math.max(1, n / 8);
            const random = repeatableRandom(1);
            for (let r = 0; r < n; r++) for (let c = 0; c < n; c++) {
                let h = 0;
                switch (this.params.initialPerturbation) {
                case 'Tower': h = Math.exp(-0.5 * ((r - middle) ** 2 + (c - middle) ** 2) / sigma ** 2); break;
                case 'NSGradient': h = 0.5 * (r - (n - 1) / 2) * (2 / n); break;
                case 'EWGradient': h = 0.5 * (c - (n - 1) / 2) * (2 / n); break;
                case 'Random': h = 0.1 * (random() - 0.5); break;
                }
                H[r * n + c] = h;
            }
        }

        addWave(row, col, height = 1) {
            const { n, state: { H } } = this;
            const sigma = Math.max(1.5, n / 16);
            for (let r = 0; r < n; r++) for (let c = 0; c < n; c++) {
                let dc = Math.abs(c - col);
                if (this.params.horizontalWrap) dc = Math.min(dc, n - dc);
                H[r * n + c] += height * Math.exp(-0.5 * ((r - row) ** 2 + dc ** 2) / sigma ** 2);
            }
        }

        applyWalls({ U, V }) {
            const { n } = this;
            for (let c = 0; c < n; c++) V[c] = V[n * n + c] = 0;
            for (let r = 0; r < n; r++) {
                const west = r * (n + 1);
                if (this.params.horizontalWrap) U[west] = U[west + n];
                else U[west] = U[west + n] = 0;
            }
        }

        computeSlopes({ U, V, H }, out) {
            const { n, fU, fV, coriolis, wind } = this;
            const { dX, G, HBackground, dragConst, horizontalWrap } = this.params;
            for (let r = 0; r < n; r++) for (let c = 0; c < n; c++) {
                const i = r * n + c, u = r * (n + 1) + c;
                fU[i] = coriolis[r] * 0.5 * (U[u] + U[u + 1]);
                fV[i] = coriolis[r] * 0.5 * (V[i] + V[i + n]);
                out.H[i] = -HBackground * ((U[u + 1] - U[u]) / dX + (V[i + n] - V[i]) / dX);
            }
            for (let r = 0; r < n; r++) {
                for (let c = 0; c <= n; c++) {
                    const u = r * (n + 1) + c;
                    let push = 0;
                    if (horizontalWrap || (c > 0 && c < n)) {
                        const east = r * n + c % n, west = r * n + (c + n - 1) % n;
                        push = 0.5 * (fV[west] + fV[east]) - G * (H[east] - H[west]) / dX;
                    }
                    out.U[u] = push - dragConst * U[u] + wind[r];
                }
            }
            for (let c = 0; c < n; c++) out.V[c] = out.V[n * n + c] = 0;
            for (let i = n; i < n * n; i++) {
                out.V[i] = -0.5 * (fU[i - n] + fU[i]) - G * (H[i] - H[i - n]) / dX - dragConst * V[i];
            }
        }

        // One 4th-order Runge-Kutta step.
        step() {
            const { state, stage, slopes, params: { dT } } = this;
            this.computeSlopes(state, slopes[0]);
            for (const [k, part] of [[1, 0.5], [2, 0.5], [3, 1]]) {
                for (const name of ['U', 'V', 'H']) {
                    const from = state[name], to = stage[name], slope = slopes[k - 1][name];
                    for (let i = 0; i < to.length; i++) to[i] = from[i] + part * dT * slope[i];
                }
                this.applyWalls(stage);
                this.computeSlopes(stage, slopes[k]);
            }
            for (const name of ['U', 'V', 'H']) {
                const value = state[name];
                const [a, b, c, d] = slopes.map((slope) => slope[name]);
                for (let i = 0; i < value.length; i++) value[i] += dT / 6 * (a[i] + 2 * b[i] + 2 * c[i] + d[i]);
            }
            this.applyWalls(state);
        }

        // Flow at a cell centre: [eastward, southward], m/s.
        flowAt(row, col) {
            const { n, state: { U, V } } = this;
            const u = row * (n + 1) + col, v = row * n + col;
            return [0.5 * (U[u] + U[u + 1]), 0.5 * (V[v] + V[v + n])];
        }

        // Largest height difference from level, or Infinity once the model has blown up.
        highest() {
            let largest = 0;
            for (const h of this.state.H) {
                if (!Number.isFinite(h)) return Infinity;
                largest = Math.max(largest, Math.abs(h));
            }
            return largest;
        }
    }

    const api = { Model, coriolisRows, maxStableStep };
    if (typeof module !== 'undefined' && module.exports) module.exports = api;
    else root.Solver = api;
})(typeof window !== 'undefined' ? window : globalThis);
