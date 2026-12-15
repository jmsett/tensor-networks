# Tensor networks: an illustrated introduction

**Page:** https://jmsett.github.io/tensor-networks/

A short introduction to tensor networks for students without prior knowledge:
tensors as shapes with legs, contraction and factoring, matrix product states,
DMRG, and quantics tensor trains. Static figures are SVG (TikZ), animations are
WebP (Manim); the DMRG animation shows a real ITensor simulation.

Static site: `index.html`, `style.css`, `img/`. Simulation: `dmrg-toy/`.

## How it was made

**Figures and animations**

- Static figures: [TikZ](https://tikz.dev) (LaTeX), converted to SVG with
  [dvisvgm](https://dvisvgm.de); fonts Fira Sans, Fira Mono and Source Serif.
- Animations: [Manim Community Edition](https://www.manim.community) 0.22
  (Cairo renderer, transparent background), frames extracted with
  [FFmpeg](https://ffmpeg.org) and encoded as lossless animated WebP with
  [Pillow](https://python-pillow.org).
- DMRG simulation behind the DMRG animation: [ITensor](https://itensor.org)
  (ITensors.jl 0.9, ITensorMPS.jl 0.4, Julia 1.11), see below.
- Page: Markdown converted to HTML with [pandoc](https://pandoc.org).

**Claude Code skills**

- [find-skills](https://github.com/vercel-labs/skills): to search for a skill on
  diagram design.
- [diagram-design](https://github.com/cathrynlavery/diagram-design): design rules
  for the figures (a single accent colour for the focal element, plain dashed
  callouts, a fixed set of text styles).
- [ponytail-review](https://ponytail.dev): final check of the repository before
  publishing.

## DMRG toy simulation (`dmrg-toy/`)

Ground state of a transverse-field Ising chain of N = 5 spins (qubits) with
open boundaries,

    H = -J Σ Z_i Z_{i+1} - h Σ X_i,    J = h = 1   (energies in units of J),

found with two-site DMRG in ITensor: random initial MPS (bond dimension 2,
seed 1234), 3 sweeps, maximal bond dimension 16, truncation cutoff 1e-12.
After every two-site update (24 in total) the script records the energy, the
bond dimensions and the 2^5 = 32 amplitudes of the current state, and compares
them with the exact ground state from diagonalizing the 32 × 32 matrix: the
energy goes from +1.373 to the exact -6.0267, and the relative 2-norm error of
the state drops from 1.38 to 1.6 × 10⁻⁴. The animation plots these recorded
steps (`output/dmrg_toy.json`).

Run: `cd dmrg-toy && julia --project=. -e 'using Pkg; Pkg.instantiate()' && julia --project=. dmrg_toy.jl`
