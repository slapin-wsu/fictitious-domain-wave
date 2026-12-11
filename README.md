# Wave scattering by a quarter-disc obstacle

Interactive 3D animation of a 2D wave equation solution computed with a
mixed finite element / fictitious domain method
(R. Glowinski and S. Lapin, *Solution of a wave equation by a mixed finite
element – fictitious domain method*, Computational Methods in Applied Mathematics, vol. 4).

**Open the page:** `index.html` (one self-contained file: HTML, CSS and JavaScript,
no libraries, works offline).

## Simulation settings
- Domain (0,1)×(0,1), absorbing boundary
- Grid 100×100 (h = 1/100), 500 time steps (Δt = 1/500), wave speed c = 1
- Obstacle: quarter disc of radius 2/5 in the lower-right corner, 25 boundary intervals
- Initial condition: φ₀ = cos²(2πr) for r ≤ 1/4 around (½, ½), φ₁ = 0

## Run your own simulation: `app/`

**https://slapin-wsu.github.io/fictitious-domain-wave/app/**

Change the grid size, time steps, obstacle radius, wave speed and starting pulse, then
press *Run simulation*. The original C++ solver runs in your own browser: it is compiled
to WebAssembly and runs in a background thread, so nothing is sent to a server. The paper
settings take about 5 seconds on a laptop.

- `app/source/wave_web.cpp`: the solver. It is `wave_2004.cpp` with the settings
  read at start-up instead of fixed when compiling. Its output files are byte-for-byte
  identical to the original program's, checked at the paper settings and at changed settings.
- `app/source/build.sh`: compiles it with Emscripten 3.1.74 into `wave.js` + `wave.wasm`.
- `app/worker.js`: runs the solver and collects the snapshots; `app/index.html` is the page.

## Using the viewer
- Play / pause, time slider, speed
- Drag to rotate, scroll to zoom, *Top* for a map view
- Click the energy chart to jump to a time
- Keyboard: Space = play/pause, ← → = step
