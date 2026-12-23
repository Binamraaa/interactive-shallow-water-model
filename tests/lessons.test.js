// Runs every lesson and checks that what its text claims really happens.
const test = require('node:test');
const assert = require('node:assert');
const S = require('../settings.js');
const { Model } = require('../solver.js');
const { LESSONS } = require('../lessons.js');

function play(lesson, change = {}, watch = () => {}) {
    const settings = { ...S.DEFAULTS, ...lesson.settings, ...change };
    for (const [name, value] of Object.entries(settings)) assert.ok(!S.check(name, value).error, `${name}=${value}`);
    const { params } = S.toModel(settings);
    const model = new Model(params);
    for (const wave of lesson.waves ?? []) model.addWave(...wave);
    const steps = Math.round(lesson.duration / params.dT);
    for (let i = 1; i <= steps; i++) { model.step(); watch(model, i * params.dT); }
    assert.ok(model.highest() < 20);
    return model;
}
const height = (model, [row, col]) => model.state.H[row * model.n + col];
function peak(model) {
    const { H } = model.state;
    let best = 0;
    H.forEach((h, i) => { if (h > H[best]) best = i; });
    return [Math.floor(best / model.n), best % model.n];
}
// Time and height of the first clear crest at a point.
function firstCrest(lesson, change) {
    let crest = null, before = 0, rising = false;
    play(lesson, change, (model, time) => {
        const h = height(model, lesson.marker);
        if (!crest && rising && h < before && before > 0.05) crest = { time, height: before };
        rising = h > before;
        before = h;
    });
    return crest;
}

test('1: the hill stays at 45° N, with clockwise flow, and collapses at the equator', () => {
    const [lesson] = LESSONS;
    const spun = play(lesson);
    assert.ok(Math.abs(height(spun, lesson.marker) - 0.8) < 0.05, height(spun, lesson.marker));
    assert.ok(spun.flowAt(14, 20)[0] > 0 && spun.flowAt(26, 20)[0] < 0); // east in the north, west in the south
    const at = {};
    play(lesson, lesson.compare.change, (model, time) => { at[time] = height(model, lesson.marker); });
    assert.ok(at[43200] < 0, `equator after half a day: ${at[43200]}`);
    const south = play(lesson, { meanLatitude: -45 });
    assert.ok(south.flowAt(14, 20)[0] < 0 && height(south, lesson.marker) > 0.7);
});

test('2: 4 times the depth halves the travel time', () => {
    const lesson = LESSONS[1];
    const shallow = firstCrest(lesson), deep = firstCrest(lesson, lesson.compare.change);
    assert.ok(Math.abs(shallow.time / 60 - 75) < 3, `shallow ${shallow.time / 60}`);
    assert.ok(Math.abs(deep.time / 60 - 37) < 2, `deep ${deep.time / 60}`);
    assert.ok(shallow.height > 0.1 && deep.height > 0.1);
});

test('3: the wave follows the coast west, and east in the south', () => {
    const lesson = LESSONS[2];
    const passing = (change) => {
        let best = 0, when = 0, middle = 0, dayOne;
        const model = play(lesson, change, (m, time) => {
            const h = height(m, lesson.marker);
            if (h > best) { best = h; when = time / 86400; }
            if (time === 86400) dayOne = peak(m);
            for (let row = 10; row < 30; row++) for (let col = 10; col < 30; col++) middle = Math.max(middle, Math.abs(height(m, [row, col])));
        });
        return { best, when, middle, dayOne, model };
    };
    const north = passing();
    assert.ok(north.best > 0.4 && Math.abs(north.when - 2.5) < 0.3, `${north.best} m after ${north.when} days`);
    assert.ok(north.middle < 0.2, `middle ${north.middle}`);
    assert.ok(north.dayOne[0] === 0 && north.dayOne[1] < 12);
    const south = passing(lesson.compare.change);
    assert.ok(south.dayOne[0] === 0 && south.dayOne[1] > 28);
    assert.ok(south.best < 0.15, `dot in the south ${south.best}`);
});

test('4: the hill drifts about 60 km west, but not with the same spin everywhere', () => {
    const lesson = LESSONS[3];
    const model = play(lesson);
    const west = (20 - peak(model)[1]) * 5;
    assert.ok(Math.abs(west - 60) <= 5, `${west} km`);
    assert.ok(height(model, peak(model)) > 0.5);
    assert.ok(Math.abs(20 - peak(play(lesson, lesson.compare.change))[1]) <= 1);
    assert.ok(20 - peak(play(lesson, { meanLatitude: -30 }))[1] > 8);
    assert.ok(Math.abs(20 - peak(play(lesson, { rotationScheme: 'WithLatitude' }))[1]) <= 1);
});

test('5: wind drives a clockwise gyre with a fast west side', () => {
    const lesson = LESSONS[4];
    const sides = (model) => {
        let west = 0, east = 0;
        for (let row = 10; row < 30; row++) {
            for (let col = 0; col < 20; col++) west = Math.max(west, Math.abs(model.flowAt(row, col)[1]));
            for (let col = 20; col < 40; col++) east = Math.max(east, Math.abs(model.flowAt(row, col)[1]));
        }
        return { west, east };
    };
    const model = play(lesson);
    const { west, east } = sides(model);
    assert.ok(west > 20 * east, `west ${west}, east ${east}`);
    assert.ok(peak(model)[1] < 5);
    assert.ok(model.flowAt(5, 20)[0] > 0 && model.flowAt(34, 20)[0] < 0);
    const even = play(lesson, lesson.compare.change);
    assert.ok(Math.abs(sides(even).west / sides(even).east - 1) < 0.05);
    assert.ok(Math.abs(peak(even)[1] - 20) <= 2);
});

test('every lesson has all its parts', () => {
    for (const lesson of LESSONS) {
        for (const part of ['title', 'question', 'look', 'result', 'why', 'maths', 'world']) assert.ok(lesson[part], part);
        assert.ok(lesson.options[lesson.answer] && lesson.compare.result && lesson.teacher.teaches && lesson.teacher.asks.length >= 3);
    }
});
