// The settings: what they may be, their defaults, reading them, and putting them in a link.
// No page code here, so the tests can run it in Node.
(function (root) {
    const { maxStableStep } = typeof require === 'function' ? require('./solver.js') : root.Solver;
    const SAFE_FRACTION = 0.7; // of the stability limit

    // Numbers, in the units shown on the page. `scale` turns them into the model's unit.
    const FIELDS = {
        ncol:         { label: 'Cells per side', min: 8, max: 128, integer: true },
        dX:           { label: 'Cell width', min: 1, max: 100, scale: 1000 },
        dT:           { label: 'Time step', min: 1, max: 10000 },
        G:            { label: 'Gravity', min: 0.0001, max: 20 },
        HBackground:  { label: 'Water depth', min: 100, max: 6000 },
        dragConst:    { label: 'Friction', min: 0, max: 100, scale: 1e-7 },
        meanLatitude: { label: 'Place on Earth', min: -90, max: 90 },
        betaFactor:   { label: 'Exaggeration', min: 0, max: 2 },
    };
    const CHOICES = {
        initialPerturbation: ['Tower', 'EWGradient', 'NSGradient', 'Random', 'Flat'],
        windScheme: ['Off', 'Uniform', 'Curled'],
        rotationScheme: ['PlusMinus', 'WithLatitude', 'Uniform', 'Off'],
        horizontalWrap: ['joined', 'walls'],
        autoStep: ['on', 'off'],
        scale: ['auto', '0.05', '0.1', '0.5', '1', '2', '5', '10', '20'],
    };
    const DEFAULTS = {
        ncol: 40, dX: 5, dT: 150, G: 0.00098, HBackground: 1000, dragConst: 5, meanLatitude: 30, betaFactor: 0.8,
        initialPerturbation: 'Tower', windScheme: 'Off', rotationScheme: 'PlusMinus', horizontalWrap: 'joined',
        autoStep: 'on', scale: 'auto',
    };
    const KINDS = {
        internal: { ncol: 40, dX: 5, dT: 150, G: 0.00098, HBackground: 1000 },
        surface:  { ncol: 64, dX: 20, dT: 70, G: 9.8, HBackground: 4000 },
    };
    // Changing one of these starts the water again; the others change it while it runs.
    const RESTARTS = ['ncol', 'dX', 'G', 'initialPerturbation'];

    // Returns { value } or { error }. Zero is a real value; an empty or wrong entry is an error.
    function check(name, entry) {
        if (CHOICES[name]) {
            return CHOICES[name].includes(String(entry)) ? { value: String(entry) } : { error: `${name} is not a known choice.` };
        }
        const field = FIELDS[name];
        const number = String(entry).trim() === '' ? NaN : Number(entry);
        if (!Number.isFinite(number)) return { error: `${field.label} needs a number.` };
        if (field.integer && !Number.isInteger(number)) return { error: `${field.label} needs a whole number.` };
        if (number < field.min || number > field.max) {
            return { error: `${field.label} must be between ${field.min} and ${field.max}.` };
        }
        return { value: number };
    }

    // Page settings to the numbers the solver uses, with the time step it will run at.
    function toModel(settings) {
        const params = {};
        for (const [name, field] of Object.entries(FIELDS)) params[name] = settings[name] * (field.scale ?? 1);
        for (const name of ['initialPerturbation', 'windScheme', 'rotationScheme']) params[name] = settings[name];
        params.horizontalWrap = settings.horizontalWrap === 'joined';
        const limit = maxStableStep(params);
        const asked = params.dT;
        if (settings.autoStep === 'on') params.dT = Math.min(asked, SAFE_FRACTION * limit); // only ever lowers it
        return { params, limit, lowered: params.dT < asked, unstable: params.dT > limit };
    }

    const waveSpeed = (params) => Math.sqrt(params.G * params.HBackground);

    function kindOf(settings) {
        const match = Object.entries(KINDS).find(([, kind]) => kind.G === settings.G);
        return match ? match[0] : 'custom';
    }

    // Height (m) at the ends of the colour scale. It depends only on the settings, never on
    // the water, so it cannot change from frame to frame.
    function colorScale(settings) {
        if (settings.scale !== 'auto') return Number(settings.scale);
        if (settings.windScheme !== 'Off' && settings.G < 0.01) {
            if (settings.windScheme === 'Curled') return 10;
            return settings.horizontalWrap === 'joined' ? 20 : 5;
        }
        return { Random: 0.05, NSGradient: 0.5, EWGradient: 0.5 }[settings.initialPerturbation] ?? 1;
    }

    // Flow (m/s) drawn as a full-length arrow: 1, 2 or 5 times a power of ten.
    function fullArrow(settings) {
        const typical = 0.5 * colorScale(settings) * Math.sqrt(settings.G / settings.HBackground);
        const power = 10 ** Math.floor(Math.log10(typical));
        const digit = typical / power;
        return power * (digit < 1.5 ? 1 : digit < 3.5 ? 2 : digit < 7.5 ? 5 : 10);
    }

    function formatFlow(speed) {
        if (speed >= 0.995) return `${speed.toFixed(1)} m/s`;
        if (speed >= 0.00995) return `${(speed * 100).toFixed(1)} cm/s`;
        return `${(speed * 1000).toFixed(speed < 0.000995 ? 2 : 1)} mm/s`;
    }

    const formatDuration = (seconds) => {
        if (seconds < 5400) return `${Number((seconds / 60).toPrecision(2))} minutes`;
        if (seconds < 129600) return `${Number((seconds / 3600).toPrecision(2))} hours`;
        return `${Number((seconds / 86400).toPrecision(2))} days`;
    };

    function toQuery(settings) {
        return new URLSearchParams(Object.keys(DEFAULTS).map((name) => [name, String(settings[name])])).toString();
    }

    // Unknown or wrong entries in a link fall back to the defaults and are listed in `errors`.
    function fromQuery(query) {
        const settings = { ...DEFAULTS };
        const errors = [];
        for (const [name, text] of new URLSearchParams(query)) {
            if (!(name in DEFAULTS)) continue;
            const { value, error } = check(name, text);
            if (error) errors.push(error);
            else settings[name] = value;
        }
        return { settings, errors };
    }

    const api = {
        FIELDS, DEFAULTS, KINDS, RESTARTS, check, toModel, waveSpeed, kindOf, colorScale, fullArrow,
        formatFlow, formatDuration, toQuery, fromQuery,
    };
    if (typeof module !== 'undefined' && module.exports) module.exports = api;
    else root.Settings = api;
})(typeof window !== 'undefined' ? window : globalThis);
