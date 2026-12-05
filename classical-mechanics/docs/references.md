# Mechanics and programming references

This architecture is an engineering synthesis. The books explain physical and
programming principles; they do not prescribe this module tree or prove these
numerical implementations correct.

## Physical theory

- Goldstein, Poole and Safko, *Classical Mechanics*, third edition. Chapters 1–2
  supply constrained analytical mechanics; Chapters 4–5 supply rigid-body
  kinematics, inertia and dynamics. The supplied local file is named
  `Goldstein(1950)-Classical_Mechanics.pdf`, but its title page identifies the
  third edition.
- Bernard Brogliato, *Nonsmooth Impact Mechanics: Models, Dynamics and Control*,
  Springer, 1996. Chapters 4–6 concern collision dynamics, unilateral constraints,
  complementarity and restitution.

The implemented gear model is ideal rolling, not resolved tooth contact. The
rigid-body splitting method, numerical projection and active-set implementation
are explicit algorithm choices and are verified independently against analytic
benchmarks and reference algebra.

## Programming structure

- Edsger W. Dijkstra, [A Discipline of Programming](https://research.tue.nl/en/publications/a-discipline-of-programming/),
  Prentice-Hall, 1976. The consulted manuscript
  [The characterization of semantics](https://www.cs.utexas.edu/~EWD/transcriptions/EWD04xx/EWD401.html)
  motivates reasoning through initial conditions and required final conditions.
- Dahl, Dijkstra and Hoare, [Structured Programming](https://www.cs.ox.ac.uk/publications/publication8218-abstract.html),
  Academic Press, 1972. Dijkstra's
  [Notes on Structured Programming](https://www.cs.utexas.edu/~EWD/transcriptions/EWD02xx/EWD249/EWD249.html)
  motivates refinement through abstraction levels.
- Dijkstra, [On representational abstraction](https://www.cs.utexas.edu/~EWD/transcriptions/EWD03xx/EWD393.html):
  distinguish physical meaning from array layouts and numerical representations.
- Dijkstra, [On the role of scientific thought](https://www.cs.utexas.edu/~EWD/transcriptions/EWD04xx/EWD447.html):
  examine physics, numerical accuracy, rendering and performance as separate
  concerns with defined interfaces.

The applied discipline is to state contracts, keep each operation at one level
of abstraction, bound iterative computations, and distinguish an implemented
specification from its fitness as a physical approximation. Tests provide
evidence for the stated benchmarks; they are not formal proofs for every input.

## Nonlinear numerical integration

- Hans C. Andersen, [RATTLE: A velocity version of the SHAKE algorithm for
  molecular dynamics calculations](https://doi.org/10.1016/0021-9991(83)90014-1),
  *Journal of Computational Physics* 52, 24–34 (1983). The nonlinear rotary
  formulation uses the constrained Verlet structure: position correction along
  starting constraint normals and endpoint momentum tangency. This algorithm
  is an additional numerical source; it is not attributed to Goldstein or
  Brogliato. Convergence and energy tests exercise this implementation.

## Mechanism specification

The wheel counts, layout, tooth phases, carrier attachments, pin geometry and
inertia estimates are ported from the supplied HTML's `ANTIKYTHERA` definition
and `buildMechanism` assembly. They are recorded in
`examples/antikythera/assets/antikythera-reference.json`; the native runtime consumes generated C++
aggregates. The astronomical-ratio tests use independently stated expected
cycle ratios, rather than the HTML's approximate kinematic solver results.
