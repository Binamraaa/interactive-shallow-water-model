"""Physics checks for shallow_water_model.py. Run: python -m unittest discover tests"""
import json
import shutil
import subprocess
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import shallow_water_model as model


def settings(**changes):
    return {**model.DEFAULT_PARAMS, **changes}


def run(params, steps, state=None, watch=None):
    U, V, H = state or model.initialize_state(params)
    f, _ = model.calculate_coriolis_parameter(params)
    wind = model.calculate_wind_forcing(params)
    for _ in range(steps):
        with np.errstate(all="ignore"):
            U, V, H = model.step_rk4(U, V, H, params, f, wind)
        if watch:
            watch(U, V, H)
        if not np.isfinite(H).all() or np.abs(H).max() > 1e6:
            break
    return U, V, H


def bump_drift(days=30, **changes):
    """East-west speed (m/s, east positive) of the bump the page starts with."""
    params = settings(dT=2000.0, dragConst=0.0, **changes)
    n = params["ncol"]
    wave = np.exp(2j * np.pi * np.arange(n) / n)
    phase = []
    steps = int(days * 86400 / params["dT"])
    run(params, steps, watch=lambda U, V, H: phase.append(np.angle((H[:, :n].sum(axis=0) * wave).sum())))
    settled = np.unwrap(phase)[steps // 6:]  # skip the first gravity waves
    slope = np.polyfit(np.arange(len(settled)) * params["dT"], settled, 1)[0]
    return slope * n * params["dX"] / (2 * np.pi)


class Rotation(unittest.TestCase):
    def test_earth_strength_and_latitude_in_every_scheme(self):
        for scheme in ("PlusMinus", "Uniform", "WithLatitude"):
            for latitude in (-60, 0, 30, 60):
                f, _ = model.calculate_coriolis_parameter(settings(rotationScheme=scheme, meanLatitude=latitude))
                expected = -2 * 7.2921e-5 * np.sin(np.radians(latitude))
                self.assertAlmostEqual(f.mean(), expected, delta=1e-8, msg=f"{scheme} {latitude}")

    def test_top_row_is_north(self):
        _, latitude = model.calculate_coriolis_parameter(settings())
        self.assertGreater(latitude[0], latitude[-1])

    def test_rotation_grows_toward_the_pole(self):
        for scheme in ("PlusMinus", "WithLatitude"):
            for latitude, stronger in ((30, 0), (-30, -1)):
                f, _ = model.calculate_coriolis_parameter(settings(rotationScheme=scheme, meanLatitude=latitude))
                self.assertEqual(np.abs(f).max(), abs(f[stronger]), msg=f"{scheme} {latitude}")

    def test_flow_turns_right_in_the_north_and_left_in_the_south(self):
        for latitude, sign in ((45, 1), (-45, -1)):  # positive V flows south
            params = settings(rotationScheme="Uniform", meanLatitude=latitude, G=0.0, dragConst=0.0)
            n = params["ncol"]
            eastward = (np.ones((n, n + 1)), np.zeros((n + 1, n)), np.zeros((n, n + 1)))
            _, V, _ = run(params, 10, eastward)
            self.assertGreater(sign * V[n // 2, n // 2], 0)


class RossbyWaves(unittest.TestCase):
    def test_bump_drifts_west_under_plusminus(self):
        self.assertLess(bump_drift(), -0.02)

    def test_bump_drifts_west_in_the_southern_hemisphere_too(self):
        self.assertLess(bump_drift(meanLatitude=-30.0), -0.02)

    def test_bump_stays_put_with_uniform_rotation(self):
        self.assertLess(abs(bump_drift(rotationScheme="Uniform")), 0.002)

    def test_with_latitude_drift_is_too_small_to_see(self):
        drift = bump_drift(rotationScheme="WithLatitude")
        self.assertLess(drift, 0)
        self.assertGreater(drift, -0.008)


class WavesAndStability(unittest.TestCase):
    def test_wave_speed_matches_theory(self):
        for G, depth in ((9.8e-4, 1000.0), (9.8, 4000.0)):
            n, dX, speed = 40, 1e4, np.sqrt(G * depth)
            period = 2 * n * dX / speed
            params = settings(ncol=n, dX=dX, G=G, HBackground=depth, dT=period / 400, rotationScheme="Off", dragConst=0.0)
            shape = np.repeat(np.cos(np.pi * (np.arange(n) + 0.5) / n)[:, None], n + 1, axis=1)
            signal = []
            run(params, 400, (np.zeros((n, n + 1)), np.zeros((n + 1, n)), shape.copy()),
                lambda U, V, H: signal.append((H * shape).sum()))
            first, second = np.where(np.diff(np.sign(signal)))[0][:2]
            measured = 2 * n * dX / ((second - first) * 2 * params["dT"])
            self.assertAlmostEqual(measured / speed, 1, delta=0.01)

    def test_limit_separates_stable_from_unstable(self):
        base = settings(ncol=20, dX=1e4, G=9.8, initialPerturbation="Random")
        limit = model.max_stable_dt(base)
        self.assertAlmostEqual(limit, 101, delta=1)
        for fraction, stable in ((0.7, True), (0.99, True), (1.03, False)):
            np.random.seed(0)
            _, _, H = run({**base, "dT": fraction * limit}, 1200)
            self.assertEqual(bool(np.isfinite(H).all() and np.abs(H).max() < 1), stable, msg=fraction)

    def test_page_and_model_agree_on_the_limit(self):
        node = shutil.which("node")
        if not node:
            self.skipTest("Node is not installed")
        cases = [settings(), settings(G=9.8, HBackground=4000.0, dX=2e4, ncol=64), settings(dragConst=1e-5),
                 settings(rotationScheme="WithLatitude", meanLatitude=85.0, dX=1e5), settings(rotationScheme="Off"),
                 settings(rotationScheme="Uniform", meanLatitude=-90.0, dX=1e5, G=1e-5, HBackground=10.0)]
        script = ("const s=require('./solver.js');const c=JSON.parse(require('fs').readFileSync(0,'utf8'));"
                  "console.log(JSON.stringify(c.map(s.maxStableStep)))")
        out = subprocess.run([node, "-e", script], input=json.dumps(cases), capture_output=True, text=True,
                             cwd=ROOT, check=True)
        for page, case in zip(json.loads(out.stdout), cases):
            self.assertAlmostEqual(page / model.max_stable_dt(case), 1, places=9)


JS_RUN = """
const { Model } = require('./solver.js');
const cases = JSON.parse(require('fs').readFileSync(0, 'utf8'));
console.log(JSON.stringify(cases.map(({ params, start, steps }) => {
    const model = new Model(params);
    if (start) model.state.H.set(start);
    for (let i = 0; i < steps; i++) {
        if (i === 50) model.addWave(5, 2);
        model.step();
    }
    return Object.fromEntries(Object.entries(model.state).map(([name, grid]) => [name, Array.from(grid)]));
})));
"""


class JavaScriptMatchesPython(unittest.TestCase):
    """The page runs solver.js. It must give the same numbers as this Python reference."""

    def test_same_defaults(self):
        node = shutil.which("node")
        if not node:
            self.skipTest("Node is not installed")
        script = "const s=require('./settings.js');console.log(JSON.stringify(s.toModel(s.DEFAULTS).params))"
        out = subprocess.run([node, "-e", script], capture_output=True, text=True, cwd=ROOT, check=True)
        for name, value in json.loads(out.stdout).items():
            expected = model.DEFAULT_PARAMS[name]
            if isinstance(value, float) or (isinstance(value, int) and not isinstance(value, bool)):
                self.assertAlmostEqual(value / expected, 1, places=9, msg=name)
            else:
                self.assertEqual("" if value == "Off" and name == "windScheme" else value, expected, msg=name)

    def test_same_numbers(self):
        node = shutil.which("node")
        if not node:
            self.skipTest("Node is not installed")
        noise = np.random.default_rng(0).normal(size=(24, 24))
        small = dict(ncol=24, dT=1500.0)
        cases = {
            "page defaults": (settings(), None),
            "tsunami": (settings(ncol=64, dX=2e4, dT=70.0, G=9.8, HBackground=4000.0), None),
            "walls, curled wind": (settings(**small, horizontalWrap=False, windScheme="Curled"), None),
            "uniform wind, no drag": (settings(**small, windScheme="Uniform", dragConst=0.0), None),
            "south, with latitude": (settings(**small, rotationScheme="WithLatitude", meanLatitude=-50.0), None),
            "south, plusminus": (settings(**small, meanLatitude=-30.0, initialPerturbation="NSGradient"), None),
            "uniform rotation": (settings(**small, rotationScheme="Uniform", initialPerturbation="EWGradient"), None),
            "no rotation": (settings(**small, rotationScheme="Off"), None),
            "noise, walls": (settings(**small, horizontalWrap=False), noise),
        }
        steps = 300
        sent = [{"params": p, "steps": steps, "start": None if h is None else h.ravel().tolist()}
                for p, h in cases.values()]
        out = subprocess.run([node, "-e", JS_RUN], input=json.dumps(sent), capture_output=True, text=True,
                             cwd=ROOT, check=True)
        for (name, (params, start)), page in zip(cases.items(), json.loads(out.stdout)):
            state = model.initialize_state(params)
            if start is not None:
                state[2][:, :-1] = start
            state = run(params, 50, state)
            model.add_wave(state[2], 5, 2, params)
            U, V, H = run(params, steps - 50, state)
            for grid, expected in (("U", U), ("V", V), ("H", H[:, :-1])):
                with self.subTest(case=name, grid=grid):
                    self.assertGreater(np.abs(expected).max(), 0)
                    error = np.abs(np.reshape(page[grid], expected.shape) - expected).max()
                    self.assertLess(error / np.abs(expected).max(), 1e-10)


class AddedWaves(unittest.TestCase):
    def test_wave_lands_where_clicked_and_wraps(self):
        params = settings()
        H = np.zeros((40, 41))
        model.add_wave(H, 10, 0, params)
        self.assertEqual(np.unravel_index(H[:, :40].argmax(), (40, 40)), (10, 0))
        self.assertAlmostEqual(H[10, 39], H[10, 1])
        np.testing.assert_array_equal(H[:, 40], H[:, 0])


if __name__ == "__main__":
    unittest.main()
