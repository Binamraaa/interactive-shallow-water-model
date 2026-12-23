# Interactive Shallow Water Model

Make waves in a spinning ocean, in your browser: **[waves.binamrabhusal.com.np](https://waves.binamrabhusal.com.np/)**

![The model running: a hill of water with the flow around it, next to the controls](images/screenshot.jpg)

It is made for students and teachers. There is nothing to install, and it works on phones and older laptops.

## What you can do

- **Explore:** play, pause, step and change the speed. Click or drag on the water to make waves. Most controls work while the water moves. A simple view has 5 controls, and an advanced view has all of them.
- **Lessons:** five guided lessons. Each one asks for a prediction, runs the model, says what to look for, explains why, and changes one thing to test the explanation.
- **For teachers:** what each lesson teaches, questions to ask, and answers.
- **Share:** a link opens the page with exactly the same settings.

| Lesson | What it shows |
|---|---|
| 1. A hill of water that stays up | Geostrophic balance |
| 2. Deeper water, faster waves | Wave speed and tsunamis |
| 3. Waves that hug the coast | Kelvin waves |
| 4. Slow waves that drift west | Rossby waves |
| 5. Wind, and currents like the Gulf Stream | Wind-driven gyres and western boundary currents |

## The model

It solves the **linear** shallow water equations:

- `du/dt = +f v - g dh/dx - r u + W`
- `dv/dt = -f u - g dh/dy - r v`
- `dh/dt = -H (du/dx + dv/dy)`

Here `u` and `v` are the flow east and north, `h` the height above level, `H` the depth, `g` gravity, `f = 2Ω sin(latitude)` the effect of Earth's spin, `r` friction and `W` the wind.

**What it leaves out:** it is linear, so waves pass through each other unchanged. The sea floor is flat, and waves never break. It suits waves that are much lower than the water is deep, and many times longer than it is deep.

**What is exaggerated:** by default, `f` changes with latitude far more than on Earth, so that Rossby waves are visible on a 200 km map. "Earth's real change" is there too, but its effect is too small to see.

**Gravity:** 9.8 m/s² gives surface waves and tsunamis. The default, 0.00098 m/s², is the reduced gravity felt by slow waves between layers inside the ocean.

**Numerics:** an Arakawa C-grid with 4th-order Runge–Kutta steps. A step is stable up to about `dX / sqrt(g H)`; the page keeps it at 70 % of that limit or less.

**Direction:** row 0 of the grid is the north edge. In the code, positive `V` points south, so the Coriolis parameter there has the opposite sign to the usual `f`.

## The files

| File | What it does |
|---|---|
| `solver.js` | The model the page runs |
| `shallow_water_model.py` | The same model in Python with NumPy, kept as the reference |
| `settings.js` | Allowed settings, defaults, safe time step, links |
| `lessons.js` | The lessons and teacher notes |
| `view.js`, `main.js` | Drawing and page logic |
| `original_script/` | The first version, with Matplotlib |

A change to the physics must be made in both `solver.js` and `shallow_water_model.py`. The tests check that they give the same numbers.

## Run it and test it

Serve the folder and open http://localhost:8000:

```bash
python -m http.server
```

The tests need Python with NumPy, and Node. They check the physics, compare the two solvers, and run every lesson to confirm that what it says really happens:

```bash
python -m unittest discover tests
node --test tests/settings.test.js tests/lessons.test.js
```

## License

MIT. See [LICENSE](LICENSE).
