// Page logic: reads the settings, runs the Python model in Pyodide and draws it with Plotly.
const { FIELDS, MODES, readNumber, waveSpeed, chooseStep, formatTime } = window.Settings;
const el = (id) => document.getElementById(id);

const NUMBER_INPUTS = {
    ncol: 'ncol', dX: 'dX', dT: 'dT', ntAnim: 'ntAnim', G: 'G', HBackground: 'HBackground',
    dragConst: 'dragConst', meanLatitude: 'meanLatitude', betaFactor: 'betaFactor',
    fixedZmin: 'zminInput', fixedZmax: 'zmaxInput',
};
const CHOICES = { initialPerturbation: 'initialPerturbation', windScheme: 'windScheme', rotationScheme: 'rotationScheme' };
const SWITCHES = { horizontalWrap: 'horizontalWrap', autoStep: 'autoStep', useFixedScale: 'fixedScaleCheckbox' };
const BLOWN_UP = 1e4; // metres; waves here start near 1 m

const runButton = el('runButton');
const stopButton = el('stopButton');
const chart = el('plotlyChart');

let pyodide = null;
let ready = false;
let defaults = {};
let params = {};
let running = false;
let currentStep = 0;
let frameRequest = null;
let pendingWaves = [];

// --- Settings ---
function readSettings() {
    const settings = { interpolateRotation: defaults.interpolateRotation ?? true };
    const errors = [];
    for (const [name, id] of Object.entries(NUMBER_INPUTS)) {
        const { value, error } = readNumber(name, el(id).value);
        el(id).setAttribute('aria-invalid', String(Boolean(error)));
        if (error) errors.push(error);
        else settings[name] = value;
    }
    for (const [name, id] of Object.entries(CHOICES)) settings[name] = el(id).value;
    for (const [name, id] of Object.entries(SWITCHES)) settings[name] = el(id).checked;
    if (settings.useFixedScale && settings.fixedZmin >= settings.fixedZmax) {
        errors.push('Fixed min must be below fixed max.');
        el('zminInput').setAttribute('aria-invalid', 'true');
    }
    return { settings, errors };
}

function showDefaults() {
    for (const [name, id] of Object.entries(NUMBER_INPUTS)) {
        el(id).value = Number((defaults[name] / (FIELDS[name].scale ?? 1)).toPrecision(10));
    }
    for (const [name, id] of Object.entries(CHOICES)) el(id).value = defaults[name];
    for (const [name, id] of Object.entries(SWITCHES)) el(id).checked = defaults[name];
}

function applyMode() {
    const mode = MODES[el('waveMode').value];
    if (mode) for (const [name, value] of Object.entries(mode)) el(NUMBER_INPUTS[name]).value = value;
    updateReadouts();
}

function updateReadouts() {
    const { settings, errors } = readSettings();
    const match = Object.entries(MODES).find(([, mode]) => mode.G === settings.G);
    el('waveMode').value = match ? match[0] : 'custom';
    const stepInfo = el('stepInfo');
    if (errors.length) {
        el('waveInfo').textContent = '';
        stepInfo.textContent = errors.join(' ');
        stepInfo.classList.add('warning');
        return;
    }
    const speed = waveSpeed(settings);
    const kmh = speed * 3.6;
    const width = settings.ncol * settings.dX;
    el('waveInfo').textContent = `Wave speed: ${speed.toPrecision(3)} m/s (${kmh >= 10 ? kmh.toFixed(0) : kmh.toFixed(1)} km/h). `
        + `Crossing the ${Math.round(width / 1000)} km map takes ${formatTime(width / speed)}.`;
    const step = chooseStep(settings);
    const seconds = (value) => `${value < 10 ? value.toFixed(1) : Math.floor(value)} s`;
    let text = `Longest stable step: ${seconds(step.limit)}. `;
    if (step.unstable) text += `Your ${seconds(step.dT)} step is too long, so the model will blow up.`;
    else if (step.lowered) text += `Using ${seconds(step.dT)} instead of ${seconds(settings.dT)}.`;
    else text += `Using ${seconds(step.dT)}.`;
    stepInfo.textContent = text;
    stepInfo.classList.toggle('warning', step.unstable);
}

function setStatus(text, isWarning = false) {
    el('status').textContent = `Status: ${text}`;
    el('status').classList.toggle('warning', isWarning);
}

function enableControls(enabled) {
    document.querySelectorAll('.main-container input, .main-container select').forEach((input) => {
        if (input.id === 'showArrows') return; // safe to change at any time
        const unusedScale = (input.id === 'zminInput' || input.id === 'zmaxInput') && !el('fixedScaleCheckbox').checked;
        input.disabled = !enabled || unusedScale;
    });
}

// --- Running the model ---
async function loadModel() {
    try {
        setStatus('Loading Python...');
        pyodide = await window.loadPyodide();
        setStatus('Loading NumPy...');
        await pyodide.loadPackage('numpy');
        const response = await fetch('shallow_water_model.py');
        if (!response.ok) throw new Error(`could not fetch the model (${response.status})`);
        await pyodide.runPythonAsync(await response.text());
        const proxy = pyodide.globals.get('DEFAULT_PARAMS');
        defaults = proxy.toJs({ dict_converter: Object.fromEntries });
        proxy.destroy();
        showDefaults();
        enableControls(true);
        updateReadouts();
        runButton.disabled = false;
        ready = true;
        setStatus('Ready.');
    } catch (error) {
        fail('Could not load the model', error);
    }
}

function fail(what, error) {
    console.error(what, error);
    stop();
    setStatus(`${what}: ${String(error.message ?? error).trim().split('\n').pop()}`, true);
}

function start() {
    if (running || !ready) return;
    const { settings, errors } = readSettings();
    if (errors.length) { setStatus(errors[0], true); return; }
    params = { ...settings, dT: chooseStep(settings).dT };
    try {
        pyodide.globals.set('params_js', params);
        pyodide.runPython(`
params = params_js.to_py() if hasattr(params_js, 'to_py') else dict(params_js)
U, V, H = initialize_state(params)
coriolis_f, _ = calculate_coriolis_parameter(params)
wind_U = calculate_wind_forcing(params)
`);
        currentStep = 0;
        pendingWaves = [];
        running = true;
        runButton.disabled = true;
        stopButton.disabled = false;
        enableControls(false);
        draw();
        setStatus('Running...');
        frameRequest = requestAnimationFrame(frame);
    } catch (error) {
        fail('Could not start', error);
    }
}

function stop() {
    if (frameRequest) cancelAnimationFrame(frameRequest);
    frameRequest = null;
    if (!running) return;
    running = false;
    runButton.disabled = false;
    stopButton.disabled = true;
    enableControls(true);
    setStatus('Stopped. Run starts again from the beginning.');
}

function frame() {
    if (!running) return;
    try {
        for (const [row, col] of pendingWaves) pyodide.runPython(`add_wave(H, ${row}, ${col}, params)`);
        pendingWaves = [];
        const highest = pyodide.runPython(`
with np.errstate(all='ignore'):
    for _ in range(${params.ntAnim}):
        U, V, H = step_rk4(U, V, H, params, coriolis_f, wind_U)
float(np.max(np.abs(H))) if np.isfinite(H).all() else float('inf')
`);
        currentStep += params.ntAnim;
        if (highest > BLOWN_UP) {
            stop();
            setStatus(`The model blew up after ${currentStep} steps because the time step is too long.`, true);
            return;
        }
        draw();
        frameRequest = requestAnimationFrame(frame);
    } catch (error) {
        fail('Could not run a step', error);
    }
}

// --- Drawing ---
function fromPython(expression) {
    const proxy = pyodide.runPython(expression);
    const value = proxy.toJs();
    proxy.destroy();
    return value;
}

function colorRange(height) {
    if (params.useFixedScale) return [params.fixedZmin, params.fixedZmax];
    let low = Infinity, high = -Infinity;
    for (const row of height) for (const value of row) { low = Math.min(low, value); high = Math.max(high, value); }
    const middle = (low + high) / 2;
    const reach = 0.7 * Math.max(0.1, high - low);
    return [middle - reach, middle + reach];
}

function arrowTrace(kmPerCell) {
    const every = Math.max(1, Math.round(params.ncol / 14));
    const first = Math.floor(every / 2);
    const [east, south] = fromPython(`[a[${first}::${every}, ${first}::${every}].copy() for a in flow_at_centers(U, V)]`);
    let fastest = 0;
    east.forEach((row, r) => row.forEach((u, c) => { fastest = Math.max(fastest, Math.hypot(u, south[r][c])); }));
    const x = [], y = [];
    if (fastest > 0) {
        const scale = 0.9 * every * kmPerCell / fastest;
        east.forEach((row, r) => row.forEach((u, c) => {
            const dx = u * scale, dy = south[r][c] * scale; // y is km from the north edge, so south is +y
            if (Math.hypot(dx, dy) < 0.08 * every * kmPerCell) return;
            const x1 = (first + c * every + 0.5) * kmPerCell + dx / 2;
            const y1 = (first + r * every + 0.5) * kmPerCell + dy / 2;
            const barb = (turn) => [x1 - 0.3 * (dx * Math.cos(turn) - dy * Math.sin(turn)), y1 - 0.3 * (dx * Math.sin(turn) + dy * Math.cos(turn))];
            const [ax, ay] = barb(0.5), [bx, by] = barb(-0.5);
            x.push(x1 - dx, x1, ax, null, x1, bx, null);
            y.push(y1 - dy, y1, ay, null, y1, by, null);
        }));
    }
    return { x, y, type: 'scatter', mode: 'lines', line: { color: '#222', width: 1.3 }, hoverinfo: 'skip', showlegend: false };
}

function draw() {
    const height = fromPython('H[:, :-1].copy()');
    const [zmin, zmax] = colorRange(height);
    const km = params.dX / 1000;
    const width = params.ncol * km;
    const centers = Array.from({ length: params.ncol }, (_, i) => (i + 0.5) * km);
    const traces = [{
        x: centers, y: centers, z: height, type: 'heatmap', colorscale: 'YlGnBu', reversescale: true,
        zmin, zmax, zsmooth: 'best', colorbar: { title: 'Height (m)', titleside: 'right' },
    }];
    if (el('showArrows').checked) traces.push(arrowTrace(km));
    const edge = (text, y, yanchor) => ({ text, x: 0.5, xref: 'paper', y, yref: 'paper', yanchor, showarrow: false, font: { size: 14 } });
    const time = formatTime(currentStep * params.dT);
    Plotly.react(chart, traces, {
        title: `Height difference from level after ${time}`,
        dragmode: false,
        xaxis: { title: 'Distance east (km)', range: [0, width], constrain: 'domain' },
        yaxis: { title: 'Distance from the north edge (km)', range: [width, 0], scaleanchor: 'x', constrain: 'domain' },
        annotations: [edge('<b>North</b>', 1, 'bottom'), edge('<b>South</b>', 0, 'top')],
        margin: { l: 60, r: 20, b: 60, t: 80, pad: 4 },
    });
    el('simTime').textContent = `Simulation Time: ${time}`;
}

function dropWave(event) {
    if (!running || event.button !== 0 || !chart._fullLayout) return;
    const { xaxis, yaxis } = chart._fullLayout;
    const box = chart.getBoundingClientRect();
    const km = params.dX / 1000;
    const col = Math.floor(xaxis.p2d(event.clientX - box.left - xaxis._offset) / km);
    const row = Math.floor(yaxis.p2d(event.clientY - box.top - yaxis._offset) / km);
    if (row >= 0 && col >= 0 && row < params.ncol && col < params.ncol) pendingWaves.push([row, col]);
}

// --- Help window ---
function showHelp(visible) {
    el('helpModal').classList.toggle('hidden', !visible);
    el('helpModalOverlay').classList.toggle('hidden', !visible);
}

// --- Events ---
runButton.addEventListener('click', start);
stopButton.addEventListener('click', stop);
chart.addEventListener('pointerdown', dropWave, true);
el('waveMode').addEventListener('change', applyMode);
document.querySelector('.main-container').addEventListener('input', (event) => {
    if (event.target.id !== 'waveMode') updateReadouts();
    if (ready && !running && !readSettings().errors.length) setStatus('Ready.');
});
el('fixedScaleCheckbox').addEventListener('change', () => enableControls(!running));
el('showArrows').addEventListener('change', () => { if (ready && currentStep > 0 && !running) draw(); });
document.querySelectorAll('form').forEach((form) => form.addEventListener('submit', (event) => event.preventDefault()));
el('helpButton').addEventListener('click', () => showHelp(true));
for (const id of ['closeHelpModal', 'closeHelpModalBottom', 'helpModalOverlay']) el(id).addEventListener('click', () => showHelp(false));

enableControls(false);
loadModel();
