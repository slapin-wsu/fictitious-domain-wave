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

## Using the viewer
- Play / pause, time slider, speed
- Drag to rotate, scroll to zoom, *Top* for a map view
- Click the energy chart to jump to a time
- Keyboard: Space = play/pause, ← → = step
