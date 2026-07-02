# Collapse Explainer

An interactive, browser-based walk through how gravitational collapse is modelled —
from "why 16 shells" to a full 3D view, and a WebXR (VR) mode with an in-VR control
board. Every trajectory shown is real solver output, never cartoon data.

**Live site:** https://mugonmuydesk.github.io/collapse-explainer/

## What this is (and is not) claiming

- We do **not** claim black holes exist, and we do **not** claim they don't. That claim
  never appears here, in either direction.
- The two branches you can switch between are two **assumptions**, not two facts:
  "Pure GR" (no quantum flux — a horizon forms) and "LMH flux" (Mersini-Houghton's
  2014 radiation model — the collapse stalls just outside the horizon). Same sixteen
  shells, same equations of motion, different assumption about the quantum flux.
  The point of the toggle is that **the assumption decides the fate**.
- Mersini-Houghton's paper and Frolov's critique are treated here as two important
  pieces of exploratory mathematics, each a corollary of its chosen static spacetime
  state. We would not expect either to represent real physics as published; both moved
  the field forward, and together they point at what actually has to be computed —
  the transient. (A third lever position, "Transient", is present in VR and locked:
  not yet computed. That's deliberate honesty, not a missing feature.)
- Every visual layer is labelled **PHYSICS** (driven by the 16 numbers) or
  **DECORATION** (textures, backdrop — orientation aids). The sun surface and star
  field are decoration. The radii, the charts, the horizon hoops are physics.

## Provenance of the data

`data.js` is baked by `bake_data.py` from validated solver artifacts:

- **pure-gr**: Oppenheimer–Snyder dust collapse (16 shells, M0=4, R0=40), integrated
  with RK4; horizon-crossing time matches the analytic free-fall formula to 4
  significant figures.
- **lmh-flux**: the clean branch of a Notch-4.5-style shell solver implementing the
  LMH flux model — the same runs behind our reproduction study of the 2014 paper's
  figures. Its late-time behaviour is an analytic attractor of the closure (the
  near-horizon stall), not a numerical accident.

## Running locally

It's a static page — serve this directory any way you like:

```bash
python3 -m http.server 8000
# open http://localhost:8000/
```

VR requires a secure context (https or localhost). The live Pages URL works directly
in a Quest browser.

## Credits

- Textures: [Solar System Scope](https://www.solarsystemscope.com/textures/) (CC BY 4.0).
- Built with [three.js](https://threejs.org/).
- Method note: this artifact was built by directing AI research agents; every number
  on the page can be regenerated from the bake script and the cited solver outputs,
  whoever or whatever wrote the code.
