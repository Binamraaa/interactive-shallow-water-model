// Reading and checking the settings. No page code here, so the tests can run it in Node.
(function (root) {
    const EARTH_OMEGA = 7.2921e-5; // rad/s, as in shallow_water_model.py
    const SAFE_FRACTION = 0.7;     // of the stability limit

    // Numbers the page can set. `scale` turns the value on the page into the model's unit.
    const FIELDS = {
        ncol:        { label: 'Grid size', min: 8, max: 128, integer: true },
        dX:          { label: 'Grid spacing', min: 1, max: 100, scale: 1000 },
        dT:          { label: 'Time step', min: 1, max: 10000 },
        ntAnim:      { label: 'Steps per frame', min: 1, max: 50, integer: true },
        G:           { label: 'Gravity', min: 0.00001, max: 20 },
        HBackground: { label: 'Mean depth', min: 10, max: 10000 },
        dragConst:   { label: 'Drag', min: 0, max: 100, scale: 1e-7 },
        meanLatitude: { label: 'Mean latitude', min: -90, max: 90 },
        betaFactor:  { label: 'Beta factor', min: 0, max: 5 },
        fixedZmin:   { label: 'Fixed min', min: -1000, max: 1000 },
        fixedZmax:   { label: 'Fixed max', min: -1000, max: 1000 },
    };

    const MODES = {
        internal: { ncol: 40, dX: 5, dT: 150, ntAnim: 5, G: 0.00098, HBackground: 1000 },
        surface:  { ncol: 64, dX: 20, dT: 70, ntAnim: 1, G: 9.8, HBackground: 4000 },
    };

    // Returns { value } or { error }. Zero is a real value; an empty or wrong entry is an error.
    function readNumber(name, text) {
        const field = FIELDS[name];
        const number = String(text).trim() === '' ? NaN : Number(text);
        if (!Number.isFinite(number)) return { error: `${field.label} needs a number.` };
        if (field.integer && !Number.isInteger(number)) return { error: `${field.label} needs a whole number.` };
        if (number < field.min || number > field.max) {
            return { error: `${field.label} must be between ${field.min} and ${field.max}.` };
        }
        return { value: number * (field.scale ?? 1) };
    }

    const waveSpeed = (p) => Math.sqrt(p.G * p.HBackground);

    function largestCoriolis(p) {
        const f = (latitude) => 2 * EARTH_OMEGA * Math.abs(Math.sin(latitude * Math.PI / 180));
        const edgeRows = (p.ncol - 1) / 2;
        if (p.rotationScheme === 'Uniform') return f(p.meanLatitude);
        if (p.rotationScheme === 'PlusMinus') return f(p.meanLatitude) * (1 + p.betaFactor * edgeRows / (p.ncol / 2));
        if (p.rotationScheme === 'WithLatitude') {
            let largest = 0;
            for (let row = -edgeRows; row <= edgeRows; row++) {
                largest = Math.max(largest, f(Math.max(-90, Math.min(90, p.meanLatitude - row * p.dX / 110e3))));
            }
            return largest;
        }
        return 0;
    }

    // Same formula as max_stable_dt in shallow_water_model.py.
    function maxStableStep(p) {
        const wave = 8 * p.G * p.HBackground / p.dX ** 2;
        return Math.sqrt(8) / (Math.sqrt(wave + largestCoriolis(p) ** 2) + p.dragConst);
    }

    // The step to run with. Automatic mode only ever lowers it.
    function chooseStep(p) {
        const limit = maxStableStep(p);
        const dT = p.autoStep ? Math.min(p.dT, SAFE_FRACTION * limit) : p.dT;
        return { dT, limit, lowered: dT < p.dT, unstable: dT > limit };
    }

    function formatTime(seconds) {
        if (seconds < 7200) return `${(seconds / 60).toFixed(0)} minutes`;
        if (seconds < 172800) return `${(seconds / 3600).toFixed(1)} hours`;
        return `${(seconds / 86400).toFixed(1)} days`;
    }

    const api = { FIELDS, MODES, readNumber, waveSpeed, maxStableStep, chooseStep, formatTime };
    if (typeof module !== 'undefined' && module.exports) module.exports = api;
    else root.Settings = api;
})(typeof window !== 'undefined' ? window : globalThis);
