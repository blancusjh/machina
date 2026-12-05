# Physical model and evolution architecture

The public abstraction is a physical model, a physical state and an evolution
operator. The model and state are C++ aggregates, instantiated through their
properties. There are no `define_model` or `define_state` operations.

## Physical definitions

`PhysicalModel` stores `RigidBody`, `RotatingBody`, `UniformGravity`,
`TorsionalSpring`, `ViscousBearing`, `IdealGearMesh`, `PinAndSlot` and `AngularStop` definitions.
Each named interaction encodes a physical assumption. Numerical tolerances,
Jacobians, contact active sets and graphics resources are absent from the model.
Physical force and restitution relationships are evaluated in `physics/laws.cpp`,
without any step size or integrator dependency. Integration routines consume
their results rather than redefining the laws for each numerical method.

`PhysicalState` stores time and each body's configuration and momentum. Rigid
body orientation is a unit quaternion mapping body coordinates to world
coordinates. Both momenta are in the world frame. Axial bodies store unwrapped
angle and axial angular momentum. Every physical parameter is in SI units.

Axial and spatial bodies use separate index spaces. An interaction's `BodyId`
currently addresses only the rotating-body collection. General spatial joints
will require an additional typed attachment representation.

Physical observations have explicit names: `kinetic_energy`, `potential_energy`,
`total_energy`, `linear_momentum`, `angular_momentum` and `angular_velocity`.
The angular-momentum observation sums spatial rigid bodies about the world
origin; fixed-axis support reactions prevent a general conservation assertion
for an arbitrary axial assembly.

## Evolution contract

The abstract physical operator is

\[
T_{\Delta t}S(t)=S(t+\Delta t).
\]

The executable approximation is `evolve_step(model, state, dt, inputs,
integrator, options)`. It returns `EvolutionResult`, separating the next physical
state from numerical diagnostics. The input state remains unchanged. A failed
call throws an exception and returns no partially advanced state.

Preconditions: finite and physically valid model parameters, correctly sized
state and inputs, unit orientations, nonpenetrating initial stop configurations,
admissible gear positions and velocities, a representable nonnegative time
increment, and positive numerical tolerances and budgets. Inputs are constant
over the requested interval. Sampled controllers or varying external loads make
successive calls at their prescribed times.

Postconditions: the requested timestamp is reached, all state fields are finite,
orientations remain normalized, stop configurations remain admissible, and gear
constraint residuals satisfy the configured acceptance tolerance. `dt=0` returns
the unchanged state. Substep, nonlinear projection and active-set budgets bound execution; a singular
system or exhausted budget fails explicitly.

The options' `constraint_tolerance` is used as an absolute threshold for
metre-valued gear position residuals, metre-per-second velocity residuals, and
radian stop proximity. These scales coincide numerically in this initial small
model; a larger implementation should expose distinct dimensional tolerances.

## Mathematical representation

The private `Formulation` in the numerical layer lowers an ideal external gear
interaction to

\[
r_a(\theta_a-\theta_c)+r_b(\theta_b-\theta_c)-C_0=0.
\]

It constructs the Jacobian and solves the reduced constraint system

\[
A=JM^{-1}J^T,\qquad A\lambda=b.
\]

Momentum projection applies `J^T lambda`. SHAKE/RATTLE position correction
uses `M^-1 J(q_start)^T lambda`, with a Newton solve using the endpoint
Jacobian. The associated momentum correction is divided by the drift step;
endpoint momenta are then projected onto the endpoint tangent space. Freezing
the correction normals at the beginning of the step avoids substituting an
energy-damping endpoint position projection for constrained dynamics. Constraint errors and Jacobians are computational quantities,
not physical objects or laws. The first implementation computes this formulation
per evolution call; a future reusable compiled formulation can live behind the
same public contract.

The hand-written dense solver scales rows and uses partial pivoting. It does not
silently regularize or discard a dependent constraint. Contact uses an active-set
solve with nonnegative normal impulses, followed by verification of inactive
contact inequalities. Restitution is applied to approach velocity. Events are
located within the integrator's drift subflow, rather than claiming exact impact
times for the underlying accelerated trajectory.

## Numerical guarantees

Velocity Verlet uses kick, drift and kick for position-dependent conservative
forces. Symplectic Euler uses kick then drift. Linear gear projection restricts
these dynamics to the admissible subspace. For pin-and-slot constraints,
the constrained Verlet method uses the SHAKE/RATTLE position and momentum
updates. The implemented continuously rotating branch requires the slot centre
to lie inside the pin circle; dead-centre and intermittent engagement branches
are not yet supported. Free rigid-body drift splits the
rotational Hamiltonian into principal-axis subflows; the second-order version
uses the symmetric X/2, Y/2, Z, Y/2, X/2 composition. World angular momentum
stays fixed in each free rotational subflow.

Viscous bearing decay uses its exponential subflow on either side of the
conservative step, followed by gear momentum projection. These dissipative
operations and restitution impacts do not preserve the conservative symplectic
or energy guarantees. Projection, event handling and numerical tolerances are
explicit implementation choices; agreement with a textbook framework does not
prove the implementation correct.

## Presentation boundary

The `RenderAdapter` receives a const `PhysicalState` and sets Filament transforms.
Visual tooth profiles, bevels, spokes, patina, engravings, casework and
exploded offsets are presentation data. The state never contains a Filament
entity. Presentation consumes the gears module; the gears module has no
dependency on presentation. Disabling the viewer removes all graphics dependencies
from the build.

The desktop application samples physical inputs and advances at 240 Hz. Camera
movement, rendering and material adjustments operate independently. Python calls
the same C++ library; it does not implement a second mechanics solver. Model and
state objects must not be mutated concurrently while an evolution call reads
them.

## Pin-and-slot formulation

Let `phi = theta_pin - theta_carrier`, `k = centre_distance / pin_radius`,
and `psi` be the offset direction in the carrier frame. Geometry requires the
line from the slot centre to the pin to lie on the slot axis. On the rotating
branch, its unwrapped angle is

```
f(phi) = phi + atan2(k sin(phi-psi), 1-k cos(phi-psi))
f'(phi) = (1-k cos(phi-psi)) / (1-2k cos(phi-psi)+k^2)
C = pin_radius * (theta_slot-theta_carrier-f(phi))
```

Multiplying by the pin radius gives a metre-valued residual, consistent with
gear mesh residuals. The derivative and residual are private numerical
representations of the physical interaction. They are not public ontology
operations. The Jacobian is evaluated at each configuration; no constant lunar
ratio is used to evolve the actual eccentric model.

The model constructor assembles 19 independent constraints on 20 axial bodies.
The native scene uses `ArborMount` data to reconstruct carried centres from
carrier angles. Its dials read the associated body angles, and its phase ball
reads the lunar angle relative to the solar angle. None of those display
operations can write to `PhysicalState`.

A proportional crank controller, sampled at 240 Hz, computes a torque from its
speed error and clamps the motor contribution to 0.4 mN m. It passes that torque
through `PhysicalInputs`; inertia and constraint reactions determine the
resulting acceleration. The controller is an application-level physical input,
not an integrator or a trajectory assignment.

Each gear owns its physical tooth orientation in `Gear::tooth_orientation`.
The renderer and elastic contact phase use this same geometry. Decorative
spokes and exploded-view groups are compiled separately in
`src/presentation/antikythera_appearance.inc`; the mechanism constructor and
the core can be built without that presentation definition.

## Astronomical observations

`dial_turns` and `read_astronomy` belong to the mechanisms module. They read
body angles and momenta to report calendar positions, zodiac longitudes,
lunar elongation and illumination, cycle indices and lunar speed departure.
They neither advance nor modify the physical state. Lunar illumination is
`(1-cos(theta_moon-theta_sun))/2`; the display phase is the wrapped relative
angle. Calendar and cycle observations use fractional turns and also support
negative unwrapped angles. The example eclipse-cell classification follows
the HTML reference and is not an astronomical ephemeris.

The phase ball is attached to the lunar hand and rotates relative to the solar
hand; the Sun emblem and rays are attached to the solar hand. The two-dimensional
phase diagram reads the same elongation. Bronze/crystal switching changes only
render materials and inscription overlays. Physical masses, inertia and
constraints remain properties of the model. Crystal casework has black edge
supports and translucent covers; gears and pointers retain their metal finish.
Front-facing bronze plates use a uniform clean finish with engraved markings.

Camera orbit, Shift-drag translation and zoom affect only the viewer. The
mechanism is presented without a floor or display plinth, and the camera can
orbit underneath it. Adjustable sunlight is a directional rendering light;
it is independent of the mechanically driven solar pointer.

The side crank's presentation frame maps its local Z axis onto world X. Its
angle is the negative of drive arbor A's angle, as in the reference's ideal
right-angle transmission display. This assembly has no independent state or
inertia in the current physical model. The shaft has a geometric passage through
the right wall; the exterior wheel and grip rotate entirely outside the case.
The case is presentation geometry, with no physical collision surfaces.
Geometric assembly clearance and the numerical gear constraints are therefore
separate checks. A general contact implementation would require collision shapes
in the physical model, contact detection and contact impulses in the evolution
layer; it cannot be supplied by the render adapter.

`shaft_geometry` reconstructs each visible arbor's axial span from wheel and
pointer attachment positions. This replaces a uniform full-depth shaft that
placed internal shaft caps coplanar with the covers. Carried studs end at their
carrier wheel; fixed coaxial rotors use nested tubes with clearance. Only the
Sun/Moon outlet and the five rear dial outlets have bearing openings in the
covers. The plate meshes contain through holes at these positions. Shafts
follow their attachment groups in exploded views, rather than retaining their
assembled length while the wheels and covers move apart. The geometry tests
check these clearances without a graphics backend or an evolution call.
