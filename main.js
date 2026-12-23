// Page logic: runs the solver, and connects it to the controls, the lessons and the drawing.
(function () {
    const S = window.Settings;
    const { Model } = window.Solver;
    const { LESSONS } = window.Lessons;
    const { WaterView } = window;
    const el = (id) => document.getElementById(id);

    const CROSSING_SECONDS = 20; // on screen, for a wave to cross the map (or a lesson to play) at normal speed
    const FRAME_BUDGET = 12;     // ms of solving per frame; a slow computer plays slower instead of freezing
    const BLOWN_UP = 1e4;        // metres
    const calm = window.matchMedia('(prefers-reduced-motion: reduce)');

    const view = new WaterView(el('map'));
    let page = 'explore';
    let explore = { settings: { ...S.DEFAULTS }, marker: null }; // kept while the student is in a lesson
    let lesson = null;  // { index, choice, run, running, done: [bool, bool], step }
    let settings, setup, model, marker;
    let before, part = 0, seconds = 0, playing = false;
    let trace, earlierTrace = null, graphSpan;
    let pointer = null; // [row, col] under the mouse or finger

    const currentLesson = () => LESSONS[lesson.index];
    const flowAllowed = () => page !== 'lesson' || lesson.choice !== null;
    const flowStyle = () => (flowAllowed() ? el('flow').value : 'off');
    const colorScale = () => (page === 'lesson' ? currentLesson().scale : S.colorScale(settings));
    const fullArrow = () => S.fullArrow({ ...settings, scale: String(colorScale()) });
    const say = (text) => { el('spoken').textContent = text; };

    // --- The run ---
    function restart() {
        setup = S.toModel(settings);
        model = new Model(setup.params);
        if (page === 'lesson') for (const wave of currentLesson().waves ?? []) model.addWave(...wave);
        const middle = Math.floor(model.n / 2);
        if (!marker || Math.max(...marker) >= model.n) marker = [middle, middle];
        before = model.state.H.slice();
        part = seconds = 0;
        graphSpan = page === 'lesson' ? currentLesson().duration : 3 * normalRate() * CROSSING_SECONDS;
        clearTrace();
        setPlaying(false);
        showMessage('');
        drawFixedParts();
        refresh();
    }

    function setPlaying(on) {
        playing = on;
        el('play').textContent = on ? 'Pause' : 'Play';
    }

    // Model seconds per real second. It ignores the depth, so that deeper water really looks faster.
    function normalRate() {
        if (page === 'lesson') return currentLesson().duration / CROSSING_SECONDS;
        const usualDepth = settings.G < 1 ? 1000 : 4000;
        return settings.ncol * settings.dX * 1000 / Math.sqrt(settings.G * usualDepth) / CROSSING_SECONDS;
    }
    const rate = () => normalRate() * 2 ** Number(el('speed').value);

    function advance() {
        before.set(model.state.H);
        model.step();
        seconds += model.params.dT;
        record();
    }

    // Moves the model on by this many model seconds, then stops at the end of a lesson run.
    function moveOn(modelSeconds) {
        const started = performance.now();
        part += modelSeconds / model.params.dT;
        while (part >= 1) {
            advance();
            part -= 1;
            if (page === 'lesson' && lesson.running && seconds >= currentLesson().duration) { part = 1; finishLessonRun(); return; }
            if (performance.now() - started > FRAME_BUDGET) { part %= 1; break; }
        }
        if (!(model.highest() < BLOWN_UP)) {
            setPlaying(false);
            showMessage('The model blew up because the time step is too long. Turn the safe time step on, then press Reset.');
        }
    }

    function heights() {
        const { H } = model.state;
        const blend = Math.min(part, 1);
        return H.map((h, i) => before[i] + (h - before[i]) * blend);
    }

    let last = 0, lastGraph = 0, lastCalm = 0;
    function frame(now) {
        const passed = Math.min(0.1, (now - last) / 1000);
        last = now;
        if (playing) {
            moveOn(passed * rate());
            if (flowStyle() === 'dots') view.moveDots(passed, model.n, (r, c) => model.flowAt(r, c), fullArrow());
            // People who turn off motion get a new still picture twice a second instead.
            if (!calm.matches || now - lastCalm > 500) { lastCalm = now; draw(); }
            if (now - lastGraph > (calm.matches ? 500 : 125)) { lastGraph = now; drawGraphs(); }
        }
        requestAnimationFrame(frame);
    }

    // --- Drawing ---
    function draw() {
        view.draw({
            n: model.n, heights: heights(), scale: colorScale(), flow: (r, c) => model.flowAt(r, c),
            flowStyle: flowStyle(), fullArrow: fullArrow(), marker, ring: page === 'lesson' ? currentLesson().mark : null,
        });
        const days = model.n * settings.dX * 1000 / Math.sqrt(settings.G * 1000) > 86400;
        el('time').textContent = days ? `${(seconds / 86400).toFixed(1)} days` : `${Math.round(seconds / 60)} minutes`;
        showReading();
    }

    function refresh() { draw(); drawGraphs(); }

    function compass(east, south) {
        const names = ['east', 'south-east', 'south', 'south-west', 'west', 'north-west', 'north', 'north-east'];
        return names[(Math.round(Math.atan2(south, east) / (Math.PI / 4)) + 8) % 8];
    }

    function reading([row, col]) {
        const h = model.state.H[row * model.n + col];
        const digits = colorScale() < 0.5 ? 3 : 2;
        const text = `${h < 0 ? '−' : '+'}${Math.abs(h).toFixed(digits)} m`;
        if (!flowAllowed()) return text;
        const [east, south] = model.flowAt(row, col);
        const speed = Math.hypot(east, south);
        return `${text}, flow ${S.formatFlow(speed)}${speed > 0.02 * fullArrow() ? ` ${compass(east, south)}` : ''}`;
    }

    function place([row, col]) {
        const km = (cells) => Number(((cells + 0.5) * settings.dX).toFixed(0));
        return `${km(col)} km east, ${km(model.n - 1 - row)} km north`;
    }

    const showReading = () => { el('reading').textContent = pointer ? `${place(pointer)}: ${reading(pointer)}` : `White dot: ${reading(marker)}`; };

    // Axes, colour scale and arrow key: they change with the settings, never with the water.
    function drawFixedParts() {
        const width = settings.ncol * settings.dX;
        const power = 10 ** Math.floor(Math.log10(width / 4));
        const gap = [1, 2, 2.5, 5, 10].map((k) => k * power).find((g) => width / g <= 5) ?? width;
        const marks = [];
        for (let km = 0; km <= width * 1.0001; km += gap) marks.push(km);
        const label = (km) => Number(km.toPrecision(4));
        el('axis-x').innerHTML = marks.map((km, i) => `<span style="left:${100 * km / width}%">${label(km)}${i === marks.length - 1 ? ' km' : ''}</span>`).join('');
        el('axis-y').innerHTML = marks.map((km) => `<span style="top:${100 - 100 * km / width}%">${label(km)}</span>`).join('');
        el('scale-low').textContent = `−${colorScale()} m or lower`;
        el('scale-high').textContent = `+${colorScale()} m or higher`;
        drawArrowKey();
    }

    function drawArrowKey() {
        const shown = flowStyle() === 'arrows';
        el('arrow-key').hidden = !shown;
        el('flow').disabled = !flowAllowed();
        if (!shown) return;
        const length = WaterView.arrowLength(model.n, el('map').clientWidth);
        const svg = el('arrow-key').querySelector('svg');
        svg.setAttribute('width', length + 4);
        svg.querySelector('path').setAttribute('d', `M2 6H${length + 2}m-5 -3l5 3l-5 3`);
        el('arrow-key-text').textContent = `= ${S.formatFlow(fullArrow())} or more`;
    }

    // --- Graphs ---
    function clearTrace() {
        trace = { time: [seconds], height: [model.state.H[marker[0] * model.n + marker[1]]], every: 1, count: 0 };
    }

    function record() {
        if (++trace.count % trace.every) return;
        trace.time.push(seconds);
        trace.height.push(model.state.H[marker[0] * model.n + marker[1]]);
        if (trace.time.length > 1500) { // keep every second point
            trace.time = trace.time.filter((_, i) => i % 2 === 0);
            trace.height = trace.height.filter((_, i) => i % 2 === 0);
            trace.every *= 2;
        }
        if (page !== 'lesson') while (seconds > graphSpan) graphSpan *= 2;
    }

    function drawGraphs() {
        if (!window.Plotly) return;
        const { n } = model;
        const scale = colorScale();
        const layout = (xTitle, end) => ({
            margin: { l: 46, r: 8, t: 6, b: 36 }, showlegend: false, font: { size: 12, color: '#1d2a33' },
            xaxis: { title: { text: xTitle, standoff: 4 }, range: [0, end], fixedrange: true, zeroline: false, gridcolor: '#e6ebee' },
            yaxis: { range: [-scale * 1.05, scale * 1.05], fixedrange: true, nticks: 5, ticksuffix: ' m', zerolinecolor: '#8b9aa4', gridcolor: '#e6ebee' },
        });
        const line = (x, y, dash) => ({ x, y, mode: 'lines', line: { color: dash ? '#8a5a00' : '#1b5e8c', width: 2, dash: dash || 'solid' }, hoverinfo: 'skip' });
        const config = { staticPlot: true, responsive: true };
        const row = Array.from(heights().subarray(marker[0] * n, (marker[0] + 1) * n));
        window.Plotly.react(el('slice-graph'), [line(row.map((_, i) => (i + 0.5) * settings.dX), row)], layout('km east', n * settings.dX), config);
        const [unit, size] = graphSpan > 2 * 86400 ? ['days', 86400] : graphSpan > 4 * 3600 ? ['hours', 3600] : ['minutes', 60];
        const lines = [line(trace.time.map((t) => t / size), trace.height)];
        if (earlierTrace) lines.unshift(line(earlierTrace.time.map((t) => t / size), earlierTrace.height, 'dash'));
        window.Plotly.react(el('time-graph'), lines, layout(unit, graphSpan / size), config);
        el('time-help').textContent = earlierTrace ? 'Solid: this run. Dashed: the first run.' : 'It starts when you press Play.';
    }

    // --- Touching the water ---
    const strength = () => 0.5 * colorScale();

    function makeWave(cell, height = strength()) {
        model.addWave(...cell, height);
        before.set(model.state.H);
        refresh();
    }

    function moveMarker(cell) {
        marker = cell;
        earlierTrace = null;
        clearTrace();
        refresh();
    }

    const movesDot = () => page === 'lesson' || el('touch').value === 'dot';

    function setUpMap() {
        const map = el('map');
        let drag = null; // the last cell where this drag made a wave
        const cellAt = (event) => {
            const box = map.getBoundingClientRect();
            const index = (share) => Math.max(0, Math.min(model.n - 1, Math.floor(share * model.n)));
            return [index((event.clientY - box.top) / box.height), index((event.clientX - box.left) / box.width)];
        };
        map.addEventListener('pointerdown', (event) => {
            if (event.button !== 0) return;
            map.setPointerCapture(event.pointerId);
            drag = { cell: cellAt(event), made: false };
            // A finger may be about to scroll the page, so wait until it lifts or moves sideways.
            if (event.pointerType !== 'touch') touchWater(drag.cell);
        });
        function touchWater(cell) {
            const first = !drag.made;
            drag = { cell, made: true };
            if (movesDot()) moveMarker(cell);
            else makeWave(cell, first ? strength() : strength() / 2);
        }
        map.addEventListener('pointermove', (event) => {
            pointer = cellAt(event);
            if (drag) {
                const moved = Math.hypot(pointer[0] - drag.cell[0], pointer[1] - drag.cell[1]);
                if (moved >= (movesDot() ? 1 : Math.max(2, model.n / 16))) touchWater(pointer);
            }
            showReading();
        });
        map.addEventListener('pointerup', () => { if (drag && !drag.made) touchWater(drag.cell); drag = null; });
        map.addEventListener('pointercancel', () => { drag = null; });
        map.addEventListener('pointerleave', () => { pointer = null; showReading(); });
        map.addEventListener('keydown', (event) => {
            const move = { ArrowUp: [-1, 0], ArrowDown: [1, 0], ArrowLeft: [0, -1], ArrowRight: [0, 1] }[event.key];
            if (move) {
                event.preventDefault();
                const size = event.shiftKey ? 5 : 1;
                pointer = null;
                moveMarker(marker.map((at, i) => Math.max(0, Math.min(model.n - 1, at + size * move[i]))));
                say(`${place(marker)}: ${reading(marker)}`);
            } else if (event.key === 'Enter' && page !== 'lesson') {
                event.preventDefault();
                makeWave(marker);
                say('Wave made at the white dot.');
            }
        });
    }

    // --- Controls ---
    const inputs = () => document.querySelectorAll('[data-setting]');

    function showSettings() {
        for (const input of inputs()) input.value = settings[input.dataset.setting];
        el('kind').value = S.kindOf(settings);
        document.querySelectorAll('.error').forEach((p) => { p.textContent = ''; });
        document.querySelectorAll('[aria-invalid]').forEach((input) => input.removeAttribute('aria-invalid'));
        showNotes();
    }

    function showNotes() {
        const { params, limit, lowered, unstable } = setup;
        const latitude = settings.meanLatitude;
        const say = (id, text) => { el(id).textContent = text; };
        say('meanLatitude-value', latitude === 0 ? 'Equator' : `${Math.abs(latitude)}° ${latitude > 0 ? 'N' : 'S'}`);
        say('HBackground-value', `${settings.HBackground} m`);
        say('betaFactor-value', `${Math.round(settings.betaFactor * 100)} %`);
        say('dragConst-value', settings.dragConst === 0 ? 'None' : `${settings.dragConst} × 10⁻⁷ per second`);
        el('meanLatitude').setAttribute('aria-valuetext', el('meanLatitude-value').textContent);
        say('friction-note', settings.dragConst === 0 ? '' : `The flow would fade to about a third in ${S.formatDuration(1 / params.dragConst)}.`);
        const speed = S.waveSpeed(params);
        const kmh = speed * 3.6;
        say('speed-now', `Now: ${speed.toPrecision(2)} m/s, or ${Number(kmh.toPrecision(2))} km/h. A wave crosses this sea in ${S.formatDuration(params.ncol * params.dX / speed)}.`);
        say('wind-note', settings.windScheme !== 'Off' && settings.G >= 0.01
            ? 'It needs weeks, so you will not see it with fast surface waves. Choose slow waves inside the ocean.' : '');
        const short = (s) => (s < 10 ? s.toFixed(1) : String(Math.floor(s)));
        say('step-note', unstable ? `Your step is longer than the ${short(limit)} s limit, so the model will blow up.`
            : `The limit now is ${short(limit)} s. ${lowered ? `Using ${short(params.dT)} s.` : ''}`);
        el('step-note').classList.toggle('warning', unstable);
        el('betaFactor').disabled = settings.rotationScheme !== 'PlusMinus';
    }

    function changeSettings(changes) {
        settings = { ...settings, ...changes };
        explore.settings = settings;
        earlierTrace = null;
        if (S.RESTARTS.some((name) => name in changes)) {
            const wasPlaying = playing;
            restart();
            setPlaying(wasPlaying);
        } else { // takes effect at once, while the water keeps moving
            setup = S.toModel(settings);
            model.setParams(setup.params);
            drawFixedParts();
            refresh();
        }
        showNotes();
    }

    function setUpControls() {
        for (const input of inputs()) {
            const name = input.dataset.setting;
            // Typed numbers wait for Enter or leaving the box; sliders and menus act at once.
            input.addEventListener(input.type === 'number' ? 'change' : 'input', () => {
                const { value, error } = S.check(name, input.value);
                const message = el(`${name}-error`);
                if (message) message.textContent = error ?? '';
                if (error) { input.setAttribute('aria-invalid', 'true'); return; }
                input.removeAttribute('aria-invalid');
                changeSettings({ [name]: value });
                el('kind').value = S.kindOf(settings);
            });
        }
        el('kind').addEventListener('change', () => {
            changeSettings(S.KINDS[el('kind').value] ?? {});
            showSettings();
        });
        el('play').addEventListener('click', togglePlay);
        el('step').addEventListener('click', () => {
            if (page === 'lesson' && !prepareLessonRun()) return;
            setPlaying(false);
            moveOn(Math.max(model.params.dT, rate() / 2));
            refresh();
            say(`${el('time').textContent}. White dot: ${reading(marker)}`);
        });
        el('reset').addEventListener('click', () => {
            if (page === 'lesson') { lesson.running = false; showLesson(); }
            restart();
            say('Back to the start.');
        });
        el('flow').addEventListener('change', () => { drawArrowKey(); draw(); });
        el('touch').addEventListener('change', showMapHelp);
        el('simple').addEventListener('click', () => showAdvanced(false));
        el('advanced').addEventListener('click', () => showAdvanced(true));
        el('copy-link').addEventListener('click', () => copyLink(linkToHere(), el('copy-link')));
    }

    function togglePlay() {
        if (!playing && page === 'lesson' && !prepareLessonRun()) return;
        setPlaying(!playing);
        if (!playing) say(`Paused at ${el('time').textContent}.`);
    }

    function showAdvanced(on) {
        el('advanced-controls').hidden = !on;
        el('simple').setAttribute('aria-pressed', String(!on));
        el('advanced').setAttribute('aria-pressed', String(on));
    }

    function showMapHelp() {
        const keys = page === 'lesson' ? 'Or use the arrow keys.' : 'With a keyboard: arrow keys move the white dot, Enter makes a wave there.';
        el('map-help').textContent = `${movesDot() ? 'Click or drag on the water to move the white dot.' : 'Click or drag on the water to make waves.'} ${keys}`;
        el('touch-choice').hidden = page === 'lesson';
    }

    function showMessage(text) {
        el('message').textContent = text;
        el('message').hidden = !text;
    }

    // --- Links ---
    const linkTo = (hash) => `${location.origin}${location.pathname}#${hash}`;

    function linkToHere() {
        if (page === 'lesson') return linkTo(`lesson?n=${lesson.index + 1}`);
        if (page === 'teacher') return linkTo('teacher');
        const extras = new URLSearchParams({
            dot: marker.join('-'), speed: el('speed').value, flow: el('flow').value,
            view: el('advanced-controls').hidden ? 'simple' : 'advanced',
        });
        return linkTo(`explore?${S.toQuery(settings)}&${extras}`);
    }

    async function copyLink(link, button) {
        const words = button.textContent;
        try {
            await navigator.clipboard.writeText(link);
            button.textContent = 'Link copied';
            say('Link copied.');
            setTimeout(() => { button.textContent = words; }, 2000);
        } catch { // no permission: show the link so it can be copied by hand
            const box = el('link-text');
            box.hidden = false;
            box.value = link;
            box.focus();
            box.select();
        }
    }

    function openExploreLink(query) {
        const { settings: linked, errors } = S.fromQuery(query);
        const extras = new URLSearchParams(query);
        const speed = Number(extras.get('speed'));
        if (Math.abs(speed) <= 3) el('speed').value = speed;
        if (['arrows', 'dots', 'off'].includes(extras.get('flow'))) el('flow').value = extras.get('flow');
        showAdvanced(extras.get('view') === 'advanced');
        const dot = /^(\d+)-(\d+)$/.exec(extras.get('dot') ?? '');
        explore = { settings: linked, marker: dot && Math.max(+dot[1], +dot[2]) < linked.ncol ? [+dot[1], +dot[2]] : null };
        return errors.length ? `Part of this link could not be used. ${errors.join(' ')}` : '';
    }

    // --- Lessons ---
    const STEP_NAMES = ['Predict', 'Run', 'Look for', 'What happened, and why', 'Test it'];

    function openLesson(index) {
        lesson = { index, choice: null, run: 0, running: false, done: [false, false], step: 0 };
        const L = currentLesson();
        settings = { ...S.DEFAULTS, ...L.settings };
        marker = [...L.marker];
        earlierTrace = null;
        el('lesson-choice').value = String(index);
        el('lesson-title').textContent = L.title;
        const time = S.formatDuration(L.duration);
        const bodies = [
            `<fieldset><legend>${L.question}</legend>${L.options.map((text, i) => `<label class="option"><input type="radio" name="prediction" value="${i}">${text}</label>`).join('')}</fieldset>`,
            `<p>The settings are ready. Next you will see what to look for while it runs.</p><button type="button" class="primary" id="run-lesson">Play ${time}</button>`,
            `<p>${L.look}</p>`,
            `<div class="when-open"><p><strong id="verdict"></strong> ${L.result}</p><p>${L.why}</p><details><summary>Show the maths</summary><p>${L.maths}</p></details><p><strong>In the real world:</strong> ${L.world}</p></div>`,
            `<div class="when-open"><p>Change one thing, and see if the explanation holds.</p><button type="button" id="run-compare">${L.compare.button}</button><p id="compare-result" hidden>${L.compare.result}</p></div>`,
        ];
        el('lesson-steps').innerHTML = STEP_NAMES.map((name, i) => `<li><h3 tabindex="-1">Step ${i + 1} of 5: ${name}</h3>${bodies[i]}</li>`).join('');
        el('lesson-steps').querySelectorAll('[name="prediction"]').forEach((radio) => radio.addEventListener('change', () => {
            lesson.choice = Number(radio.value);
            showLesson();
            drawArrowKey();
            draw();
        }));
        el('run-lesson').addEventListener('click', () => startLessonRun(0));
        el('run-compare').addEventListener('click', () => startLessonRun(1));
        showLesson();
        restart();
    }

    function showLesson() {
        const open = [true, lesson.choice !== null, lesson.choice !== null, lesson.done[0], lesson.done[0]];
        el('lesson-steps').querySelectorAll(':scope > li').forEach((item, i) => {
            item.classList.toggle('current', i === lesson.step);
        });
        el('run-lesson').disabled = !open[1];
        // The prediction stays as it was once the student has seen the answer.
        el('lesson-steps').querySelectorAll('[name="prediction"]').forEach((radio) => { radio.disabled = lesson.done[0]; });
        for (const id of ['play', 'step', 'reset']) el(id).disabled = !open[1];
        if (lesson.done[0]) {
            const { answer, options } = currentLesson();
            // Lesson 2 asks about the second run, so its verdict waits for that run.
            const ready = lesson.index !== 1 || lesson.done[1];
            el('verdict').textContent = !ready ? '' : lesson.choice === answer ? 'Your prediction was right.' : `Not what you predicted. The answer: ${options[answer].toLowerCase()}.`;
        }
        el('compare-result').hidden = !lesson.done[1];
        el('step-back').disabled = lesson.step === 0;
        el('step-next').disabled = lesson.step === 4 || !open[lesson.step + 1];
    }

    // Keyboard and screen reader users go along to the new step.
    function goToStep(step) {
        lesson.step = step;
        showLesson();
        el('lesson-steps').children[step].querySelector('h3').focus({ preventScroll: true });
    }

    function startLessonRun(run) {
        const L = currentLesson();
        const first = lesson.run === 0 && lesson.done[0] && seconds >= L.duration ? trace : null;
        if (run === 1 && (first || lesson.run === 0)) earlierTrace = first;
        if (run === 0) earlierTrace = null;
        lesson.run = run;
        settings = { ...S.DEFAULTS, ...L.settings, ...(run ? L.compare.change : {}) };
        restart();
        lesson.running = true;
        goToStep(run === 0 ? 2 : 4);
        setPlaying(true);
        say('Running.');
    }

    // Play and One step in a lesson start its run, or carry it on.
    function prepareLessonRun() {
        if (lesson.choice === null) return false;
        if (!lesson.running) {
            if (seconds >= currentLesson().duration) restart();
            lesson.running = true;
            if (lesson.run === 0) lesson.step = 2;
            showLesson();
        }
        return true;
    }

    function finishLessonRun() {
        setPlaying(false);
        lesson.running = false;
        lesson.done[lesson.run] = true;
        goToStep(lesson.run === 0 ? 3 : 4);
        refresh();
        say('The run has finished. Read what happened.');
    }

    function setUpLessons() {
        el('lesson-choice').innerHTML = LESSONS.map((L, i) => `<option value="${i}">${i + 1}. ${L.title}</option>`).join('');
        el('lesson-choice').addEventListener('change', () => { location.hash = `lesson?n=${Number(el('lesson-choice').value) + 1}`; });
        el('step-back').addEventListener('click', () => { goToStep(lesson.step - 1); });
        el('step-next').addEventListener('click', () => { goToStep(lesson.step + 1); });
        el('teacher-lessons').innerHTML = LESSONS.map((L, i) => `<section>
            <h3>${i + 1}. ${L.title}</h3>
            <p><strong>Teaches:</strong> ${L.teacher.teaches}</p>
            <p><strong>Prediction:</strong> ${L.question}</p>
            <p><strong>Ask the class:</strong></p>
            <ol>${L.teacher.asks.map(([question]) => `<li>${question}</li>`).join('')}</ol>
            <details><summary>Answers</summary><p>Prediction: ${L.options[L.answer]}. ${L.result}</p>
            <ol>${L.teacher.asks.map(([, answer]) => `<li>${answer}</li>`).join('')}</ol></details>
            <p><a href="#lesson?n=${i + 1}">Open lesson ${i + 1}</a> <button type="button" data-lesson="${i + 1}">Copy link to lesson ${i + 1}</button></p>
        </section>`).join('');
        el('teacher-lessons').querySelectorAll('button').forEach((button) => {
            button.addEventListener('click', () => copyLink(linkTo(`lesson?n=${button.dataset.lesson}`), button));
        });
    }

    // --- Pages ---
    function openPage() {
        const [name, query = ''] = location.hash.slice(1).split('?');
        if (model && page === 'explore') explore.marker = marker;
        const next = ['explore', 'lesson', 'teacher'].includes(name) ? name : 'explore';
        const sameExplore = model && page === 'explore' && next === 'explore' && !query;
        page = next;
        setPlaying(false);
        document.querySelectorAll('nav a').forEach((link) => {
            if (link.dataset.page === page) link.setAttribute('aria-current', 'page');
            else link.removeAttribute('aria-current');
        });
        el('teacher').hidden = page !== 'teacher';
        el('model').hidden = page === 'teacher';
        el('controls').hidden = page !== 'explore';
        el('lesson').hidden = page !== 'lesson';
        el('link-text').hidden = true;
        el('copy-link').textContent = { explore: 'Copy link to these settings', lesson: 'Copy link to this lesson', teacher: 'Copy link to this page' }[page];
        for (const id of ['play', 'step', 'reset']) el(id).disabled = false;
        if (page === 'teacher') { showMessage(''); return; }
        showMapHelp();
        if (page === 'lesson') {
            const n = Number(new URLSearchParams(query).get('n'));
            openLesson(LESSONS[n - 1] ? n - 1 : lesson?.index ?? 0);
        } else if (!sameExplore) {
            const problem = query ? openExploreLink(query) : '';
            settings = explore.settings;
            marker = explore.marker;
            earlierTrace = null;
            restart();
            showSettings();
            showMessage(problem);
        }
    }

    if (calm.matches) el('flow').querySelector('[value="dots"]').remove();
    setUpControls();
    setUpMap();
    setUpLessons();
    openPage();
    window.addEventListener('hashchange', () => { openPage(); window.scrollTo(0, 0); });
    window.addEventListener('resize', () => { if (page !== 'teacher') { drawArrowKey(); draw(); } });
    el('plotly').addEventListener('load', () => { if (page !== 'teacher') drawGraphs(); });
    el('plotly').addEventListener('error', () => {
        for (const id of ['slice-graph', 'time-graph']) el(id).textContent = 'The graph could not load. Everything else still works.';
    });
    requestAnimationFrame(frame);
}());
