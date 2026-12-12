# Bernoulli's Nightmare Goes Quantum

📄 **[Read the full document (PDF)](bernoulli-nightmare-goes-quantum.pdf)**

**Canonical quantisation of a hanging pendulum chain and of a hanging string.**

In 1732 Daniel Bernoulli studied the small oscillations of a chain hanging from the ceiling. He started with a few masses tied to a thread and then moved on to a continuous chain, and the series he found for the mode shapes is what we now call the Bessel function $J_0$, almost a century before Bessel's systematic work.

This project follows the same path, from the discrete system to the continuum, but adds $\hbar$: what happens when this well-known classical system is quantised?

## Contents

- Classical Lagrangian and Hamiltonian formulation of a chain of $N$ pendulums (Legendre transform).
- Canonical quantisation of the chain: decoupling into normal modes, creation and annihilation operators, Fock states and phonons.
- Explicit continuum limit $N \to \infty$: the hanging string, with tension $\tau(y) = \lambda g (L - y)$ and Bessel-function modes. Numerically, the chain frequencies converge to the Bessel ones, and with about twelve pendulums the first mode shapes are practically indistinguishable from the continuous ones.
- Quantisation of the string as a field: the displacement operator, its canonical commutation relations and its time evolution.
- The "nightmare": zero-point fluctuations and the limits of the continuum model.

## Repository structure

| Path | Content |
|---|---|
| `bernoulli-nightmare-goes-quantum.pdf` | Full document (in Catalan) |
| `src/main.tex` | LaTeX source. The figure data are embedded in the preamble (`filecontents*`), so it compiles without external files |
| `src/genera_dades.py` | Script that regenerates the data and checks that the Cartesian and angular spectra agree (Python 3, `numpy`, `scipy`) |
| `src/figures/*.dat` | Numerical data produced by `genera_dades.py` |

## Building the PDF

From `src/`:

```bash
pdflatex main.tex
pdflatex main.tex
```

The document reads the embedded copies of the data (written as `bnq_*.dat` when compiling), not `figures/*.dat`. If you regenerate the data with `python genera_dades.py`, copy each new `.dat` file into the matching `filecontents*` block of `main.tex` and delete any existing `bnq_*.dat` before compiling.

## Author

Cesc Barrera Serra, Engineering Physics student at UPC (Barcelona). The document includes a statement on authorship and the use of AI tools.
