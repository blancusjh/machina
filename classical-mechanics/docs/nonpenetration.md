# Nonpenetration as an imposed constraint

**Current implementation: nonpenetration is detected and rejected, not enforced.**
The library rejects an intersecting initial configuration or a numerical path
whose separation cannot be certified. It does not compute contact reactions
between arbitrary material bodies. Angular-stop impulses are implemented for
their declared geometry; they do not establish general solid contact.

This document proposes that future enforcement apply to every material body,
including the resting frame. It is a design proposal only. No contact solver is
implemented by this follow-up.

## Physical formulation

For distinct bodies a and b, let g(q) be the signed normal separation of their
occupied regions, positive when separated. At each external boundary contact:

\[
g(q)\geq0,\qquad \lambda_n\geq0,\qquad g(q)\lambda_n=0.
\]

Here lambda_n is the compressive normal reaction, measured in newtons. A gap
cannot carry a reaction, and a closed contact cannot carry tension. The normal
points from a to b. The contact contributes a force -lambda_n n on a and
+lambda_n n on b at the same contact point. Their torques follow from each
force's point of application. Newton III then holds by construction. These
forces belong to `Forces::reaction`; contact is an imposed constraint, without
a global parametrization eliminating its unknown active set.

For persistent contact, the normal relative velocity is J_n(q) q_dot. Closed,
non-impacting contacts also require a nonnegative separation acceleration, with
complementarity between that acceleration and the reaction. Use the inertial
terms and imposed forces from the complete Newton–Euler equations. For hinges,
project physical contact actions into the reduced coordinates through their
point-velocity Jacobians. Rigidity and hinges retain their existing analytic
parametrizations. Free-body momenta and angular momenta receive the physical
forces and torques, expressed about the same points as those quantities of
motion.

An impact has a normal impulse P_n >= 0 rather than a finite force. For an
isolated approaching contact, v_n^+ = -e v_n^-, where e = min(e_a, e_b).
An absent body coefficient means 1; the frame uses that neutral default.
Separating contacts receive no restitution impulse. A simultaneous impact must
solve the coupled normal impulses with the bilateral constraints; applying
pairwise bounces in traversal order is insufficient. The exact restitution
formulation for simultaneous, redundant contacts must be stated and tested
before its implementation, including its kinetic-energy consequences. Contact
impulses belong to reaction impulse diagnostics, not to external control inputs.

This initial design is frictionless. Friction would require separately declared
material properties and tangential laws; it must not be invented as a numerical
stabilization. Neither friction nor restitution can make a penetrating initial
state physically admissible. Such an initial state remains rejected.

## Detection on unions of convex prisms

The body's region is the union of its placed convex prisms. Broad-phase bounds
and a hierarchy of prism bounds identify candidate body pairs. Two components
of the same rigid body are never contact partners: their overlap is part of the
same occupied region. Bodies attached to the frame remain material objects;
their prescribed coordinates do not remove their boundaries from detection.

The narrow phase uses separating axes for prism pairs, including each prism's
spatial placement. It must return a gap, oriented normal, boundary witness
points and persistent feature identifiers, rather than only a separation
boolean. Face–face, face–edge and edge–edge contacts need distinct handling.
A clipped boundary manifold supplies a small set of representative contact
points with their physical lever arms.

The union's internal faces are not contact surfaces. Candidate witnesses must
be classified against the whole occupied union, and buried features discarded.
Overlapping material components must not create duplicate reactions. Coplanar
contacts require stable merging and an explicit treatment of redundant rows.
Feature selection and row reduction are numerical choices; they must preserve
the resultant and torque of a physical contact manifold.

Continuous detection brackets the first loss of separation along the numerical
path. Translation and quaternion rotation bounds must cover all components,
including carried bodies. Tangency, nearly parallel axes and rapid thin-feature
crossing require conservative bounds. Unresolved intervals cause an explicit
failure; they cannot silently become a contact with an invented normal.

## Evolution and numerical solution

The physical contact constraint supplies gaps, normals, Jacobians and reaction
meaning. The collision law supplies restitution from body properties. Detection
geometry remains in `math/geometry`; constraint assembly belongs to
`physics/constraints`; event search, active sets and complementarity algorithms
belong to `numerics`. No solver, tolerance or cache enters a physical definition.

For a configuration q with stored mass properties, the normal response is
J_n M(q)^-1 J_n^T, coupled with bilateral gear and pin-and-slot rows. Resting
coordinates have zero mobility. Their forces are nevertheless ordinary physical
actions on the frame and must appear in support reactions. Moving off-centre
references and carried eccentric matter retain their kinetic coupling; a
per-body diagonal mass shortcut is insufficient.

An event-driven first implementation should advance to a certified impact
bracket, solve the bilateral and unilateral impulse problem, and continue from
the resulting motion. Persistent contacts then require a complementarity solve
for compressive reactions during each accepted interval. Record contact gaps,
normal velocities, impulses and energy change so the numerical result is
reviewable. A failed solve returns no partially advanced state, preserving the
current atomic evolution contract.

Any correction of position must be paired with a declared integration method
and its effect on momentum and energy. Projection alone does not enforce the
physical reaction law. Do not silently clamp penetration, regularize a singular
contact response or add a penalty spring: each changes the stated model.

## What happens to sweep certification

Today the sweep certificate proves that the attempted numerical path remains
separated; an uncertified path is rejected. It is not evidence of solved contact.

Future contact detection can reuse its motion bounds and interval subdivision
to locate the first event. After an impact changes velocity, every subsequent
path must be certified again. A pre-impact certificate does not cover a path
altered by an impulse or position correction. For maintained contact, the
certificate must establish nonnegative gaps and valid active-contact conditions,
allowing zero gap instead of requiring strict separation.

Keep the existing separated-motion path as a fast case. Preserve rejection of
unresolved geometry, inadmissible initial penetration and exhausted work
budgets. Introduce an explicit contact certificate only after its physical and
geometric conditions are defined; do not relabel today's sweep certificate.

## Risks and staged implementation

1. Extend prism separation to return boundary witnesses and normals. Test
   rotated prisms, thin features, tangency, overlapping unions and internal-face
   rejection against independent geometric constructions. Retain all existing
   separated-motion regressions.
2. Assemble physical contact actions and Jacobians for one free body against
   the frame and for two free bodies. Test Newton III, angular impulse about
   different reference points, restitution limits and nonnegative impulses.
3. Add event localization and an isolated frictionless impact. Compare with
   closed-form trajectories and demonstrate convergence under event-bracket
   refinement. Keep the current rejection behavior outside this supported case.
4. Add persistent contact and simultaneous contacts, solving the unilateral and
   bilateral equations together. Test resting support, stacks, redundant
   manifolds, hinge contact and carried eccentric matter. Establish energy and
   momentum bounds appropriate to the chosen restitution formulation.
5. Enable enforcement for every declared material body only once those cases
   pass. Recheck the Antikythera assembly for unintended material interference;
   reactions must resolve actual contact rather than hide incorrect geometry.
   Document the intentional trajectory changes and any remaining unsupported
   contact configurations.

The main risks are changing contact normals at feature transitions, grazing
and repeated impacts, redundant constraints, numerical penetration, unphysical
energy creation in simultaneous restitution, and the cost of large prism
unions. Each stage needs explicit failure diagnostics and bounded work. Until
these stages are implemented, **nonpenetration remains detected and rejected,
not enforced**.
