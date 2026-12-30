# Static shapes decide when a homogeneous quantum universe has one evolution

**Arhan Canli** (Quantavane). Preprint, version 1.1, 31 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

**Correction (version 1.1).** Conjecture 5 of version 1.0 is false as printed; a counterexample is given in the last section of the paper. The conjecture now has one more hypothesis. The theorems do not use it and are unchanged.

## The question
A homogeneous universe is described by the logarithm a of its volume and by the shape y of space. With a massless scalar field φ as clock its quantum constraint is

    −∂²Ψ/∂φ² = ΘΨ,   Θ = p² − |q|² − e^{ka} W(y) − (terms with smaller powers of the volume),

where p and q are the momenta of a and y, and W is minus the scalar curvature of space at unit volume plus the gradient energy of matter. The equation alone fixes the evolution if Θ, defined on smooth functions of compact support, has **exactly one self-adjoint extension**. Otherwise something must be added, for example a boundary condition at infinite volume.

A *static shape* is a critical point of W. At a level W > 0 there is a classical universe that keeps this shape and reaches infinite volume at a finite value of the clock.

## The results
W is a difference of a nonnegative and a positive function with bounds on their derivatives, the negative walls are timelike, and W does not fade out in any direction (assumption (1.2) of the paper).

1. **No static shape at a level ≥ 0, uniformly:** exactly one extension, and every classical universe with p_φ ≠ 0 recollapses.
2. **A well of W at a positive level:** both deficiency indices are infinite (with at least one shape variable).
3. **Unstable static shapes do no harm.** If all static shapes at levels ≥ 0 are at positive levels, nondegenerate, finite in number, and none is a local minimum, and if W does not become static at infinity (assumption (1.3) of the paper away from these shapes), there is exactly one extension.
4. So in this nondegenerate class there is exactly one extension **if and only if almost every classical universe exists for all clock times**. For finite sums of exponentials that all grow at the same rate along one direction this is a **conjecture**. Without that condition it is false: for U = e^{2x+y} + e^{2x−y} − 2e^{2x} − e^x there is exactly one extension, although an open set of classical universes ends after a finite clock time. The zero-point energy of a narrow valley of U removes the slope that the classical universe slides down.
5. **W = Σ cᵢ e^{wᵢ·y} − κ, cᵢ > 0:** one extension if inf Σ < κ, infinite indices if inf Σ > κ (at least one shape variable). For inf Σ = κ let D be the distance from 0 to the convex hull of the nonzero wᵢ: infinite indices if D < k, one extension if D > k. **The borderline D = k is open.**
6. **Products** of round spheres, compact hyperbolic spaces and a flat torus, one radius each, in every dimension: exactly one extension if and only if there is a sphere or space is flat.
7. **Compact homogeneous spaces G/H** (G compact) whose isotropy algebra fixes no direction, with all invariant metrics, invariant fluxes and finitely many exact nonlinear sigma-model waves with hyperbolic targets: exactly one extension.
8. **Two examples.** A three-sphere with left-invariant diagonal metric and a map of winding number one to a sphere of radius f (a texture): one extension if and only if f² < 2, in units 8πG = 1. A product of two or more spheres with a fluid p = −(d−2)ρ/d: above a critical amount of fluid the balanced universe expands for ever, but it is unstable, and there is still exactly one extension.

## What was known
- Closed-universe recollapse: **John Barrow**, **Gregory Galloway** and **Frank Tipler**; proof for Bianchi type IX by **Xue-feng Lin** and **Robert Wald**. Closed universes that do not recollapse: **Simone Calogero** and **J. Mark Heinzle**. Textures: **Richard Davis**.
- No quantum states follow unstable classical channels: **Ira Herbst** and **Erik Skibsted** ([arXiv:0710.0594](https://arxiv.org/abs/0710.0594)), for Schrödinger operators with potentials of degree zero and related Hamiltonians; related work by **Andrew Hassell**, **Richard Melrose** and **András Vasy**. Result 3 rests on the same mechanism, in another setting and with another proof.
- The scalar curvature functional on homogeneous metrics: **Christoph Böhm**, **McKenzie Wang** and **Wolfgang Ziller**. Homogeneous Ricci flows die in finite time on compact homogeneous spaces other than tori: **Christoph Böhm**.
- Classical and quantum completeness are different properties in general: **Jeffrey Rauch** and **Michael Reed** (1973).
- Zero-point energy that closes a narrow valley: **Barry Simon** (1983), **Martin Lüscher** (1983), **Bernard de Wit**, **Martin Lüscher** and **Hermann Nicolai** (1989).
- Several extensions for the flat isotropic universe with a positive cosmological constant: **Tomasz Pawłowski** and **Abhay Ashtekar**.
- Earlier parts of this work: [one evolution for Bianchi models](https://github.com/arhancanli/quantavane-unique-quantum-cosmology), [the mixmaster universe](https://github.com/arhancanli/quantavane-quantum-mixmaster), [billiards with walls of both signs](https://github.com/arhancanli/quantavane-quantum-billiards-evolution), [inhomogeneous models](https://github.com/arhancanli/quantavane-inhomogeneous-quantum-evolution).

The paper has more references and says what was searched. The search was limited. We make no claim of priority.

## What is not shown
- All models have finitely many variables. Nothing is proved about the full theory of quantum gravity.
- The clock is a massless scalar field. With another clock, for example a perfect fluid, the answer can be different.
- One ordering of the operator is treated, the Laplace–Beltrami ordering for the lapse proportional to the square root of the metric determinant. There is no cosmological constant.
- Open: degenerate static shapes, static shapes at level zero that are not minima, shapes that become static at infinity (for example Bianchi IX with a small amount of the fluid p = −ρ/3), the borderline D = k in result 5.
- The three-sphere as a group (Bianchi IX) is not covered by result 7. It has one extension by the mixmaster paper.
- "Waves" in result 7 are waves of matter fields. Gravitational waves are not included.
- One extension does not mean that a singularity is absent.

## Program
The proofs are by hand. `programs/checks.py` (Python 3.9 or newer without packages, about ten seconds) checks identities with fractions and tests inequalities, classical motions and the spreading of a packet at an unstable shape in floating-point arithmetic. These are tests, not proofs. The program contains controls, false statements that it has to reject. The operator parts of the proofs are not checked by a program.

    cd programs
    ./run_and_check.sh python3 checks.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. They use results of the four preprints named above. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
