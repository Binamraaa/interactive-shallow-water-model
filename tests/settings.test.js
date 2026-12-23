// Run: node --test tests/settings.test.js
const test = require('node:test');
const assert = require('node:assert');
const S = require('../settings.js');

const base = { ncol: 20, dX: 10000, dT: 150, G: 9.8, HBackground: 1000, dragConst: 0, rotationScheme: 'Off', meanLatitude: 30, betaFactor: 0.8 };

test('zero is kept, not replaced by a default', () => {
    for (const name of ['dragConst', 'betaFactor', 'meanLatitude', 'fixedZmin', 'fixedZmax']) {
        assert.deepStrictEqual(S.readNumber(name, '0'), { value: 0 }, name);
    }
});

test('empty, wrong and out-of-range entries give a message', () => {
    for (const [name, text] of [['dT', ''], ['dT', 'abc'], ['dT', '0'], ['G', '0'], ['ncol', '20.5'], ['meanLatitude', '91'], ['dragConst', '-1']]) {
        assert.ok(S.readNumber(name, text).error, `${name}=${text}`);
    }
});

test('automatic step only lowers, to 70 % of the limit', () => {
    const lowered = S.chooseStep({ ...base, autoStep: true });
    assert.ok(Math.abs(lowered.limit - 101.02) < 0.1);
    assert.ok(Math.abs(lowered.dT - 0.7 * lowered.limit) < 1e-9);
    assert.ok(lowered.lowered && !lowered.unstable);
    assert.strictEqual(S.chooseStep({ ...base, dT: 20, autoStep: true }).dT, 20);
});

test('with automatic off, a long step is kept and flagged', () => {
    const own = S.chooseStep({ ...base, autoStep: false });
    assert.strictEqual(own.dT, 150);
    assert.ok(own.unstable);
});

test('both modes are valid and stable as they come', () => {
    for (const mode of Object.values(S.MODES)) {
        const p = { ...base, rotationScheme: 'PlusMinus' };
        for (const [name, value] of Object.entries(mode)) p[name] = S.readNumber(name, value).value;
        assert.ok(p.dT <= 0.7 * S.maxStableStep(p));
    }
});

test('time is shown in a readable unit', () => {
    assert.strictEqual(S.formatTime(1800), '30 minutes');
    assert.strictEqual(S.formatTime(36000), '10.0 hours');
    assert.strictEqual(S.formatTime(864000), '10.0 days');
});
