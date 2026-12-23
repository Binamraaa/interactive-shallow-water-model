// Run: node --test tests/*.test.js
const test = require('node:test');
const assert = require('node:assert');
const S = require('../settings.js');
const { Model } = require('../solver.js');

test('zero is kept, not replaced by a default', () => {
    for (const name of ['dragConst', 'betaFactor', 'meanLatitude']) assert.deepStrictEqual(S.check(name, '0'), { value: 0 }, name);
});

test('empty, wrong and out-of-range entries give a message', () => {
    for (const [name, text] of [['dT', ''], ['dT', 'abc'], ['dT', '0'], ['G', '0'], ['ncol', '20.5'], ['meanLatitude', '91'], ['dragConst', '-1'], ['windScheme', 'Sideways']]) {
        assert.ok(S.check(name, text).error, `${name}=${text}`);
    }
});

test('the automatic step only lowers, to 70 % of the limit', () => {
    const real = { ...S.DEFAULTS, G: 9.8, dX: 10, rotationScheme: 'Off', dragConst: 0 };
    const lowered = S.toModel(real);
    assert.ok(Math.abs(lowered.limit - 101.02) < 0.1);
    assert.ok(Math.abs(lowered.params.dT - 0.7 * lowered.limit) < 1e-9);
    assert.ok(lowered.lowered && !lowered.unstable);
    assert.strictEqual(S.toModel({ ...real, dT: 20 }).params.dT, 20);
    const own = S.toModel({ ...real, autoStep: 'off' });
    assert.strictEqual(own.params.dT, 150);
    assert.ok(own.unstable);
});

test('a link brings back exactly the same settings', () => {
    const odd = {
        ncol: 53, dX: 7.25, dT: 333, G: 0.00123, HBackground: 2350, dragConst: 0, meanLatitude: -37, betaFactor: 0,
        initialPerturbation: 'Random', windScheme: 'Curled', rotationScheme: 'WithLatitude', horizontalWrap: 'walls', autoStep: 'off', scale: '2',
    };
    assert.deepStrictEqual(Object.keys(odd).sort(), Object.keys(S.DEFAULTS).sort());
    assert.deepStrictEqual(S.fromQuery(S.toQuery(odd)), { settings: odd, errors: [] });
});

test('a damaged link falls back to defaults and says so', () => {
    const { settings, errors } = S.fromQuery('ncol=99999&meanLatitude=abc&HBackground=2000&other=1');
    assert.deepStrictEqual(settings, { ...S.DEFAULTS, HBackground: 2000 });
    assert.strictEqual(errors.length, 2);
});

test('random water is the same for everyone', () => {
    const { params } = S.toModel({ ...S.DEFAULTS, initialPerturbation: 'Random' });
    assert.deepStrictEqual(new Model(params).state.H, new Model(params).state.H);
});

test('the colour scale suits 30 days of each wind', () => {
    for (const [windScheme, horizontalWrap] of [['Curled', 'walls'], ['Curled', 'joined'], ['Uniform', 'walls'], ['Uniform', 'joined']]) {
        const settings = { ...S.DEFAULTS, dT: 600, windScheme, horizontalWrap };
        const model = new Model(S.toModel(settings).params);
        for (let i = 0; i < 4320; i++) model.step();
        const used = model.highest() / S.colorScale(settings);
        assert.ok(used > 0.2 && used < 1.05, `${windScheme}, ${horizontalWrap}: ${used.toFixed(2)}`);
    }
});

test('arrow key is a round number', () => {
    assert.ok(Math.abs(S.fullArrow(S.DEFAULTS) - 0.0005) < 1e-12);
    assert.ok(Math.abs(S.fullArrow({ ...S.DEFAULTS, ...S.KINDS.surface }) - 0.02) < 1e-12);
});
