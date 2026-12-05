# Classical mechanics: definitions, laws and evolution

The public objects are a `PhysicalModel`, a `PhysicalState` and the evolution
operator. Bodies receive forces and torques individually. Every body has one `BodyId` in the model and
one corresponding entry in the state. The frame is body zero with prescribed rest. A hinge selects a rotational coordinate;
an unconstrained body retains its configuration and quantities of motion.

Headers and sources have matching directory trees. Physical namespaces omit the
`physics` segment consistently: for example, `mechanics::definitions`,
`mechanics::laws`, `mechanics::constraints` and `mechanics::evolution`.
Mathematics, numerical methods, mechanisms and presentation use
`mechanics::math`, `mechanics::numerics`, `mechanics::gears` and
`mechanics::presentation`. Public type aliases preserve concise client code.

## Definitions

The new mechanical entities are classes with private members. Their constructors
establish their domains, and their accessors expose values without permitting a
caller to bypass those domains. Compile-time checks reject aggregate construction
and missing required physical parameters. Numerical values known at runtime are
checked at construction. There is no default particle of zero mass or default
material density.

`particle.hpp` defines a positive finite mass at a finite material-frame point.
Its momentum and angular momentum are properties of that particle for a supplied
velocity. `matter.hpp` defines a nonempty particle aggregate or its continuous
limit: an occupied region and an explicitly declared positive density. A mass
distribution is derived from that matter by sums or exact region integrals and
owns its mass, centre of mass and centre-of-mass inertia. Each discrete or
continuous matter constructor derives these properties once and rejects
unrepresentable values before the matter can exist. Steiner's theorem is
its `inertia_about` property. The continuous formula contains no clipping,
diagonalization or mutable cache.

`motion.hpp` defines a configuration with finite position and unit quaternion,
and finite quantities of motion. Angular momentum is measured about the centre
of mass. `angular_momentum_about` derives it about a supplied point with the
orbital term. `force.hpp` defines a finite force at a finite point of application;
its properties include magnitude, line of action and torque about a point or
oriented axis. A zero force is valid but has no line of action. A torque carries
its body, world-frame vector and reference point; transfer uses the accompanying
resultant, while directly imposed turning actions have zero resultant.

`ForceSystem` owns forces and torques. It is built from, or extended with, already
constructed actions, and exposes read-only collections; it has no replacement by index.
A caller that imposes different actions builds a new system. `Forces`
owns the interaction, reaction and external origins. Turning actions are `Torque`
objects; there is no couple type or separate axial-torque array.

`definitions/rigid_body.hpp` defines `RigidBody`: what a rigid body is, with private
properties established at construction. It accepts supplied mass and principal
moments, or an alternative discrete/continuous matter representation that derives
them. The matter construction stores its distribution, principal moments and axes,
and Steiner inertia at its configured reference point. No evolution operation
diagonalizes an inertia tensor. A rigid body holds no kinematics: its motion is
described in `physics/kinematics`.

`constraints/rigidity.hpp` holds only the condition of rigidity: `Rigidity` tells
whether placed particles keep every distance of their matter. The parametrization
x = X + R (r − reference point) is a representation that satisfies this condition by
construction, not another constraint. A hinge owns its two body references, finite
axis point and unit direction.

`physics/state.hpp` owns one vector of body states, indexed by the same `BodyId`
as the model. `FreeBodyState` owns configuration and quantity of motion;
`HingedBodyState` owns an angle and its conjugate angular momentum. Both establish finite
values at construction and preserve them through their mutation methods. Free
orientations remain unit quaternions. The old rotor type and the separate state
vectors are deleted. The planar train retains its existing absolute angular
coordinates; the carrier changes the axis point. Every production body is now constructed from the union of its material
regions and an explicitly declared density. Physical mass distributions and
principal axes are computed once. Hinge inertias include Steiner terms and
carried masses; the stored axial inertias are not independently estimated.
For carried eccentric matter, the kinetic form has off-diagonal terms.
`model.angular_velocities(state)` applies that form to the reduced momenta;
`model.quantities_of_motion(state)` recovers each body's physical momentum
and centre-of-mass angular momentum. The isolated-body `L/I` property applies
to a stationary support. Its moving-support overload retains
`L_P = I_P omega + m (C-P) cross v_P`.

All standalone `validate`, `validate_state` and `validate_model` functions are
deleted. No admissibility module or `model.admits` method exists. Physical
classes establish parameter domains at construction, with compile-time rejection
of missing required parameters and runtime checking of finite numerical domains.
Their property mutation methods reconstruct valid objects.

`PhysicalModel` owns read-only body, hinge, interaction, constraint and geometric
collections. Its assembly methods establish references to existing bodies with
the coordinates each attachment requires before publishing the change. Cyclic
hinge support is rejected at assembly. `PhysicalState` exposes read-only body
variants; only the finite values inside their coordinate classes can change.
The frame's resting state cannot be replaced through a writable variant.

A `Solid` requires a named geometric region and finite rigid placement. Its
constructor establishes those domains; it has no density or mutable cache.
Named solids describe the geometric components of the assembled material
region. The assembly first builds that occupied region, then constructs the
physical body from it. Solids carry no independent material density or mass
distribution. Their original axial/spatial placement records remain the
boundary geometry used by the numerical sweep and presentation.

The numerical sweep certifier detects intersecting configurations and rejects
the attempted evolution. It owns its completed geometric certificates and their
invalidation when geometry or placement changes. This machinery belongs to
numerics and does not define a physical entity. State/model coordinate matching,
constraint residuals and admissible initial velocity checks are internal to the
evolution domain. General nonpenetration reactions are still unimplemented.

## Laws

`physics/laws/motion.hpp` expresses Newton II and Euler II per body:

\[
\frac{d\mathbf p_k}{dt}=\mathbf F_{k,\mathrm{interaction}}+\mathbf F_{k,\mathrm{reaction}}+\mathbf F_{k,\mathrm{external}},
\qquad
\frac{d\mathbf L_k}{dt}=\boldsymbol\tau_{k,\mathrm{interaction}}+
\boldsymbol\tau_{k,\mathrm{reaction}}+\boldsymbol\tau_{k,\mathrm{external}}.
\]

For a prescribed-axis rotor, the angular equation is scalar. For a spatial body,
it is a world-frame equation; transforming it into rotating body coordinates
would introduce the familiar transport term. The momentum-derivative functions do not
choose an integration method.

`dt_momentum` sums the impressed force vectors on a body. `dt_angular_momentum`
sums force torques about the requested stationary point and the applied torques.
Both receive the whole `Forces` value. A hinge uses the component along its axis.
No body mass or numerical integration method enters these laws.

Lex III is structural in `interaction_forces(model, state)`: it evaluates the
laws and writes both torques for each spring between modeled bodies. Uniform
gravity is an interaction with Earth outside the model, idealized as a field.
The frame is the first ordinary rigid body, returned by `model.frame()`. Its
`RestingBodyState` prescribes rest and carries no free coordinate. Springs,
bearings, stops, carrier attachments and fixed solids reference its ordinary
body index. Forces and torques on it use the same action classes and Euler/Newton
laws as every body. There is no sentinel body number, fixed flag or separate
frame force storage. Frame matter is the union of the complete fixed assembly, declared by its builder. Prescribed rest is independent of finite physical mass.

`physics/laws/collision.hpp` defines impulse as a change in momentum and Newton's
normal restitution rule. `separation_speed` applies restitution to approach;
an already separating contact does not acquire an additional impact. Finding
active contacts and solving simultaneous impulses are numerical tasks.

## Interaction laws and observables

`physics/interactions` contains uniform gravity, the torsional spring and the viscous
bearing. These are interaction laws, separate from the laws of motion.
Gravity gives mass times acceleration; a spring gives torque from angular
deformation; a viscous bearing gives torque proportional to angular velocity.

`physics/kinematics` describes motion. `RigidPlacement` is a rigid body in a
configuration and gives the position of its material points and centre of mass.
`RigidMotion` adds the quantity of motion and relates it to velocity, angular velocity
(Euler's relation in principal axes), the velocity of the reference point and of any
material point; `RigidMotion::from_velocities` builds the quantity of motion from
velocities. `HingedMotion` gives the rate of a hinge angle, at rest or relative to a
moving support. `configuration_about_axis` is the hinge parametrization.
`PointAttachment` is independent of mechanisms; gears call it `ArborMount`.
`physics/observables` computes only energy and momentum. Energy
includes the stored model's gravitational and spring potentials. External
inputs can do work. Momentum observations include every moving body, including carried matter.
Angular momentum is about the world origin and includes the orbital contribution. Fixed-axis support
reactions prevent a general conservation claim for an arbitrary rotor assembly.

`support_reactions(result)` exposes mean loads on the frame over the evolution
interval, preserving interaction, reaction and external origins. Diagnostics
retain the corresponding impulses, including instantaneous stop impacts; a
mean load is not an instantaneous impact force. Spring and exact bearing flows
record interaction impulses. Constraint projections and accepted impacts record
reaction impulses. Support impulses are obtained from the physical changes of linear and
angular momentum and the impressed actions. This includes hinge force
reactions and torques transverse to a hinge axis; a sum of scalar reduced
momenta is insufficient when axes differ. Free spatial bodies have no
support attachment. A zero interval has zero transfer.

## Physical constraints and their reactions

`physics/constraints` owns the compatibility equations, their Jacobians and the
meaning of their reactions. These quantities describe physical kinematics.
`ConstraintSystem` evaluates them at a configuration; it does not solve a linear
system or choose an integration method.

For an external gear pair with an optional carrier,

\[
C=r_a(\theta_a-\theta_c)+r_b(\theta_b-\theta_c)-C_0=0.
\]

The torque on rotor \(k\) is \(J_k^T\lambda\), where
\(J_k=\partial C/\partial\theta_k\). This constraint has units of length, so
\(\lambda\) is the tangential force between teeth. Opposite contact forces need
not produce opposite axial torques on wheels with different lever arms. The
carrier or fixed support must be included when interpreting the total reaction.

For the eccentric coupling, let \(\phi=\theta_{pin}-\theta_{carrier}\),
\(e=distance/radius\), and let \(\psi\) be the offset direction:

```
f(phi)  = phi + atan2(e sin(phi - psi), 1 - e cos(phi - psi))
f'(phi) = (1 - e cos(phi - psi)) / (1 - 2 e cos(phi - psi) + e^2)
C       = radius * (theta_slot - theta_carrier - f(phi))
```

`PinAndSlotEquation` returns the displacement and derivatives with respect to
the pin, slot and carrier angles. `ConstraintSystem` places those physical
derivatives in the rotor Jacobian. The continuously rotating branch requires
the slot centre to lie inside the pin circle. Intermittent engagement and
dead-centre branches are outside the implemented model.

Angular stops define geometry only: their two bodies, interval, normal gap and
normal Jacobian. A body optionally owns `CollisionProperties`, whose constructor
establishes restitution in [0,1]. The collision law uses `min(e_a,e_b)` with
absent declarations equal to 1. The frame retains that neutral default.
Existing stop coefficients are declared on the corresponding hinged bodies.
Nonpenetration compares the material volumes at their physical placements.
Components of the same rigid attachment can overlap as one compound volume.
The physical assembly has 21 hinged bodies, 19 ideal gear meshes (including
the lateral transmission) and one eccentric coupling.

## Physical evolution and exact partial flows

The evolution operator has the contract

\[
T_{\Delta t}S(t)=S(t+\Delta t).
\]

`physics/evolution/flow.hpp` exposes
`evolve(model, state, duration, inputs, method, options)` and `EvolutionResult`.
The numerical method supplies an approximation to this physical operator.
The input state is const; failure throws and returns no partially advanced state.

Preconditions include finite and admissible model parameters, matching dimensions,
unit orientations, admissible initial constraints and velocities, nonpenetrating
volumes, a representable nonnegative duration, and valid numerical options.
A zero duration still performs the initial checks and returns the unchanged state.

On success, the requested timestamp is reached, the state is finite, orientations
remain normalized, and the accepted configuration satisfies the constraints
within the configured tolerances. The entire numerical solid sweep, including
position corrections, must be certified. A singular system, exhausted budget,
intersection or unresolved interval fails explicitly.

`partial_flows.hpp` contains exact solutions of restricted equations:

- `impressed_impulse`: fixed configuration, with each momentum updated by duration
  times its Newton–Euler momentum derivative. Constraint reactions are applied separately.
- `translational_inertial_motion` and rotor `inertial_motion`: configuration
  advances with constant momentum, as in Lex I.
- `viscous_dissipation`: the exact exponential bearing flow at fixed configuration.
  For coupled matter, its decay uses the diagonal of the inverse kinetic form
  and the velocity offset due to companion momenta. Zero companion momentum
  does not eliminate that inertial coupling. The isolated case retains its
  original exponential arithmetic.

`principal_axis_displacement` and `principal_axis_inertial_motion` live in
`numerics/integration/principal_axis_splitting`, together with their composition.
Choosing those Hamiltonian terms is a numerical decision.

## Numerical integration, projection and certification

`numerics/integration/symplectic_euler` applies the impressed impulse before
inertial motion. `velocity_verlet` uses half of the impressed impulse, inertial
motion, then the remaining half. Both retain the original viscous half-flows,
momentum projections and impact handling in their prescribed order. They select
position-dependent interaction terms for the impulse flow and integrate viscosity
with the existing exact exponential flow. The default `interaction_forces`
evaluation includes every law; force origin is independent of this splitting.

`principal_axis_splitting` uses X, Y, Z for the first-order composition and
X/2, Y/2, Z, Y/2, X/2 for the symmetric second-order composition. Each partial
rotation is exact; choosing and composing these parts is a numerical decision.

`constraint_projection` uses the kinetic response of the parametrized assembly:

\[
A = J M(q)^{-1} J^T.
\]

The diagonal stationary-axis case reduces to the original sum of
`J_ik J_jk / I_k`. `M(q)` follows from the point-velocity Jacobians and
stored mass and inertia; it keeps both carried orbital inertia and the
translation-rotation coupling of eccentric matter. No mass integral or
eigensystem is evaluated during evolution. The inverse of a positive
quadratic form is an algebraic property in `math/algebra`.

The multiplier in a momentum projection is a time-integrated reaction, not an
instantaneous force. Each rotor receives its own angular impulse. Position
projection uses a Newton solve with the current Jacobian, while the correction
direction retains the **initial normals**. The associated momentum correction
uses the substep duration. Substituting endpoint normals for those initial
correction directions would introduce artificial dissipation and change the
implemented SHAKE/RATTLE method.

`linear_systems/gaussian_elimination` scales rows and uses partial pivoting.
It rejects rank deficiency rather than regularizing or discarding constraints.
`contact/active_set` solves nonnegative normal impulses and checks inactive
contact inequalities. Event times are located within the inertial partial flow;
they are not exact impact times of an accelerated trajectory.

`step_control` bounds substep duration using the initial angular rates, including
the relative rate of the eccentric coupling. Named constants retain the existing
angular limits and work budgets. `certification/solid_sweep` bounds motion over
an interval and bisects intervals that cannot yet be certified. Its guarantees
concern the numerical path and the declared floating-point geometry.

`constraint_displacement_tolerance` bounds gear and pin-and-slot residuals in
metres; `constraint_velocity_tolerance` bounds their velocity residuals in
metres per second; `angular_stop_gap_tolerance` bounds stop proximity in radians.
Their defaults preserve the previous numerical thresholds. Angular-stop normal
velocity and impulse use distinct named thresholds in rad/s and kg m²/s.
Dissipation and restitution remove the conservative energy guarantees. General
solid-contact impulses are not implemented. Models combining the eccentric
coupling with angular stops, or mixed spatial/rotary solids with angular-stop
events, retain their explicit rejection. See [nonpenetration](nonpenetration.md).

## Pure mathematics

`math/algebra` defines vectors, inner and cross products, Hamilton quaternion
multiplication, active rotations, tensors and dense matrix storage. It contains
no elimination or iterative equation solver. `Tensor3` exposes Cartesian indexing,
outer products, identity and trace; its symmetric eigensystem uses a closed-form
cubic and a quaternion basis. `Quaternion::from_basis` belongs to algebra.

`Region` is a union of convex prisms; `RegionShape` is its immutable shared handle.
`math/geometry/polygon` defines area, bounds and the two oriented half-plane
operations. `disjoint_prisms` partitions the union without counting overlaps twice.
`moments(region)` returns the volume, first moment vector and second moment tensor
from polynomial boundary integrals. Prism placements may have different spatial
axes. Their union is partitioned by convex-polyhedron half spaces, and the
resulting moments are exact polynomial tetrahedron integrals. Parallel prisms
retain the polygon/extrusion calculation. Region placements and the separating
axis proof use the same prism geometry, including its local quaternion. These operations have no dependency on physics.
Production body properties derive from these occupied-region integrals.

`math/geometry` also defines prism
unions, box/ring/annulus shapes, perforated plates and separation predicates.
Geometric placement and motion bounds are independent of body or integrator types.

## Mechanisms and presentation

`gears` describes general wheel geometry, mesh and pin-and-slot construction,
arbors, shaft attachments and material train assembly. Shaft attachment intervals
contain dimensions only. The library has no dial names, pointer kinds or
astronomical observations. A generic builder receives explicitly declared frame
matter rather than inventing a support material.

`examples/antikythera/` owns the specification and generated table, astronomical
readings, material hands and case, appearance, viewer, assets, command programs
and Python experiment. Its `Antikythera` extends the general `GearTrain` with its
dials and pointers. The example declares shaft attachment dimensions to the
library. `dial_turns` and `read_astronomy` observe its physical state; they do not
prescribe motion. Its calendar and eclipse readings remain illustrative.

The general `presentation` library contains mesh primitives. The example owns
pointer planes, shaft display groups, materials, engravings, cameras, exploded
views and `RenderAdapter`. The adapter consumes a const state. Physical volume
checks use assembled placement even when the viewer displays exploded geometry.
The side crank has its own rigid body and lateral hinge; an ideal 1:1
transmission retains its opposite angle relative to the drive arbor.

The viewer samples its crank controller at 60, 120 or 240 Hz. It supplies torque
as a `Torque` in `ForceSystem`, placed in `Forces::external`; inertia and constraint reactions determine acceleration.
Python calls the same C++ evolution library. Bundled Python callers use `evolve`,
so no obsolete alias is needed. Objects must not be mutated concurrently while
an evolution call reads them.

## Build and verification

`mechanics_math` supplies pure mathematics; `mechanics_core` supplies physical
definitions, laws, interactions, constraints, observables and exact partial flows.
`mechanics_numerics` implements the computational methods. `mechanics_evolution`
provides the evolution contract and links the chosen numerical implementations.
`mechanics_gears` depends only on the physical core. `mechanics_presentation`
supplies general mesh geometry. The optional `mechanics_antikythera` target is
built by the example subproject; its viewer is optional as well.
`MECHANICS_BUILD_ANTIKYTHERA=OFF` removes the example and its bindings while
retaining the library and all independent tests. Executable locations stay
unchanged for `machina` and `Run Viewer.command`.

Tests explicitly cover Corollary III for an isolated pair of spatial bodies,
Newton–Euler momentum derivatives, action/reaction balance for a spring and carried
constraints, and Verlet's quadratic energy-error bound for a conservative
oscillator. Existing analytic, nonlinear, geometry, impact, Eigen-oracle and
Python checks remain active. Regression references retain byte equality after
the reorganization; only the wall-clock computation line of the terminal audit
is excluded from comparison.

Code groups standard, third-party and project includes separately. Includes and
namespace declarations use one blank line; function definitions use two. Within
functions, a blank line separates a logical step, not every statement.

The mathematics move is verified with core (4 tests), sanitizers at `-O1`
(4 tests), and desktop (6 tests, including Python and presentation). Region tests
cover box moments, a displaced and rotated prism, overlapping unions counted
once, and convergence of faceted cylinders and annuli to their smooth closed
forms. Algebra checks include seeded Eigen comparisons and repeated eigenvalues.
`machina simulate`, `machina simulate --demo`, and `machina check` retain
byte-identical output from the preceding commit, excluding the computation time.

The particle, matter, motion and force definitions are verified with core
(5 tests), sanitizers at `-O1` (5 tests), and desktop (7 tests). C++ and Python
checks use particle aggregates and continuous region integrals, particle
momentum, Steiner's theorem, and the torque of an applied force. The three
`machina` command outputs remain byte-identical to the mathematics commit,
excluding computation time. No new ontological choice was made in this step.

The constructor-based revision additionally checks rejected physical domains,
torque transfer to the centre of mass, particle-derived rigid-body kinematics,
off-centre reference coupling and agreement of an evolving rigid body with its
particle motion. Full suites passed with core (6 tests), sanitizers at `-O1`
(6 tests) and desktop (8 tests). After moving mass derivation into matter
construction, the affected definition and rigidity tests were repeated in all
three builds, with Python additionally checked in desktop. The production model now uses the rigid-body class, hinges and a single state vector.
The refreshed `machina simulate`, `machina simulate --demo` and `machina check`
outputs are byte-identical to the preceding commit, excluding computation time.

The ordinary-frame change passed core (6 tests), sanitizers at `-O1` (6 tests)
and desktop (8 tests). Applied frame forces use ordinary body-indexed actions;
the resting coordinate remains unchanged, and support loads include springs,
bearings and impacts. All three command regressions are byte-identical to the
hinge commit, excluding computation time. The later matter-based design governs
the frame's finite physical mass; prescribed rest supplies its zero mobility.

The constructor-domain change passed core (6 tests), sanitizers at `-O1`
(6 tests), and desktop (8 tests). Python additionally passed after its fixture
was updated to attach the hinge before adding the spring that uses it. Domain
checks cover invalid physical parameters, missing supports, cyclic hinges,
read-only state variants and atomic failure of assembly changes. All three
command regressions remain byte-identical to the ordinary-frame commit,
excluding computation time. No new physical rule was introduced.

The spatial region extension passed closed-form checks for a rotated and displaced
box, a contained rotated prism and crossed prism unions. These checks establish
that occupied volume and its moments count overlaps once even when extrusion
axes differ. Core (6 tests), sanitizers at `-O1` (6 tests), and desktop (8 tests) passed.
All three `machina` outputs are byte-identical to the constructor commit,
excluding computation time. No physical parameter changes in this mathematical
extension.

The matter assembly change passed core (6 tests), sanitizers at `-O1` (6 tests),
and desktop (8 tests). Disk estimates and the hand-maintained carrier inertia
are removed. The gear-by-gear and body-by-body physical changes and every
trajectory column are reported in [matter parameters](matter-parameters.md).
The swept solid check still passes for all 172 component volumes. Changing the
mass distribution deliberately changes acceleration under the same applied
torque. Density is an explicit example parameter; visual finishes do not
supply a second physical description of the matter.

The discrete-to-continuous test samples an offset box with exactly 1,000,
10,000 and 100,000 midpoint particles. Mass and centre of mass agree with
the integrals to summation roundoff; products of inertia converge as well.
The measured trace deficits are 0.029696, 0.00594944 and 0.0013952 kg m².
They follow the independently known second-order cell-size error, and the
particle body's angular velocity converges to that of the continuous body.
Core (6 tests), sanitizers at `-O1` (6 tests), and desktop (8 tests) passed.
All three command regressions remain byte-identical to the matter commit,
excluding computation time. No new ontological decision was required.

The collision-property revision moves restitution from angular-stop geometry
to the rigid body. Existing 0.5 and 1 coefficients retain their impact outcomes
against the frame's absent (neutral 1) coefficient. Undeclared pairs now have
coefficient 1 as specified. No production masses or inertias change. Tests
cover minimum combination, absent declarations, separating contacts and
constructor rejection of invalid coefficients.
Core (6 tests), sanitizers at `-O1` (6 tests), and desktop (8 tests) passed.
All three command outputs are byte-identical to the convergence commit,
excluding computation time. The coefficient changes introduce no trajectory
change for the existing models; no ontological decision remains unresolved.

The gears/example split passed core (6 tests), sanitizers at `-O1` (6 tests),
and desktop (8 tests). A fresh example-disabled library build passed all
6 independent tests. `machina view` completed two native Metal frames and
saved a screenshot using the relocated assets. Both launch scripts pass shell
syntax checks. All three command regressions are byte-identical to the collision
commit, excluding computation time. General gear-mesh and pin-and-slot helpers
are checked independently of the example. No physical parameter or ontological
rule changed.

The coupled-bearing correction passed core (6 tests), sanitizers at `-O1`
(6 tests), and desktop (8 tests). Its analytic particle assembly has
M = [[8,6],[6,7]]: the bearing response is 0.4 rather than the isolated 1/7.
After 0.7 s with coefficient 2 and initial conjugate momentum 3, the corrected
momentum is 1.7136271915464447 instead of 2.4561922592339456 kg m²/s;
angular velocity is 0.685450876618578 instead of 0.9824769036935783 rad/s.
Masses and inertias are unchanged. This retains the physically required coupled
response even when companion momentum vanishes. All three production command
regressions remain byte-identical to the example split, excluding computation time.

The nonpenetration proposal specifies unilateral gaps and compressive reactions,
contact manifolds on prism unions, reaction forces and impulses, coupling to
bilateral constraints, continuous detection and changes to sweep certification.
Its risks and staged implementation are documented in [nonpenetration](nonpenetration.md).
This step changes documentation only. Current nonpenetration is detected and
rejected, not enforced; no arbitrary-solid contact solver has been added.
Core (6 tests), sanitizers at `-O1` (6 tests), and desktop (8 tests) passed.
All three command regressions are byte-identical to the bearing correction,
excluding computation time. No implemented physical quantity or trajectory
changes, and no new ontological decision is required for this design-only step.

The dimensional-tolerance revision replaces `constraint_tolerance` with named
bounds for displacement (m), velocity (m/s) and angular-stop gaps (rad), retaining
all three default values at 1e-10. Stop velocity and impulse thresholds are
separate named constants. Geometry roundoff bounds, facet budgets, observational
velocity thresholds and presentation bounds now have names and units; their
values are unchanged. Vector products use symmetric `a`, `b` parameters, and
angular velocities are named as velocities rather than rates.
Core (6 tests), sanitizers at `-O1` (6 tests), desktop (8 tests), and the
example-disabled library (6 tests) passed. Independent tests prove that one
dimensional bound cannot relax another; Python exposes the same properties.
The native viewer completed two frames. All three command regressions are
byte-identical to the contact-design commit, excluding computation time.
No mass, inertia, implemented trajectory or ontological rule changes.

A separate formatting commit groups example headers with project headers and
keeps short algebra members together, retaining one-line operators. A comparison
of code tokens and included-header sets establishes that this changes layout
only. Core, sanitizer and desktop rebuilds passed; the affected rigidity,
definition, region, algebra, solid, presentation and Python checks were repeated
(5 core, 5 sanitizer and 7 desktop tests). The complete physics suites passed
in the preceding tolerance phase. All three command outputs remain byte-identical,
excluding computation time.
