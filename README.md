# Tensor networks: an illustrated introduction

**Page:** https://jmsett.github.io/tensor-networks/

A short introduction to tensor networks for students without prior knowledge:
tensors as shapes with legs, contraction and factoring, matrix product states,
DMRG, and quantics tensor trains. Static figures are SVG (TikZ), animations are
WebP (Manim); the DMRG animation shows a real ITensor simulation.

Static site: `index.html`, `style.css`, `img/`.

## How it was made

**Figures and animations**

- Static figures: [TikZ](https://tikz.dev) (LaTeX), converted to SVG with
  [dvisvgm](https://dvisvgm.de); fonts Fira Sans, Fira Mono and Source Serif.
- Animations: [Manim Community Edition](https://www.manim.community) 0.22
  (Cairo renderer, transparent background), frames extracted with
  [FFmpeg](https://ffmpeg.org) and encoded as lossless animated WebP with
  [Pillow](https://python-pillow.org).
- DMRG simulation behind the DMRG animation: [ITensor](https://itensor.org)
  (ITensors.jl 0.9, ITensorMPS.jl 0.4, Julia 1.11), checked against exact
  diagonalization.
- Page: Markdown converted to HTML with [pandoc](https://pandoc.org).

**Claude Code skills**

- [find-skills](https://github.com/vercel-labs/skills): to search for a skill on
  diagram design.
- [diagram-design](https://github.com/cathrynlavery/diagram-design): design rules
  for the figures (a single accent colour for the focal element, plain dashed
  callouts, a fixed set of text styles).
- occam: review of the text and captions for a student audience (shorter,
  clearer wording).
- ponytail-review: final check of the repository before publishing.
