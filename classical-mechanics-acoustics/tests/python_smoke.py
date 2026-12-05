import math
import classical_mechanics as cm

train = cm.demonstration_train()
initial = train.initial_state
result = cm.evolve_step(train.model, initial, 1.0)
assert initial.time == 0
assert result.state.time == 1
angles = [b.angle for b in result.state.rotating_bodies]
assert abs(angles[0] - 2) < 1e-12
assert abs(angles[1] + 1) < 1e-12
assert abs(angles[2] - 1 / 3) < 1e-12
assert abs(cm.total_energy(train.model, result.state) - cm.total_energy(train.model, initial)) < 1e-14
assert not any(name in dir(cm) for name in ("Filament", "Renderer", "Eigen"))

# User-defined physical objects and state, independent of the supplied demo.
body = cm.RotatingBody()
body.name, body.inertia = "oscillator", 1.0
spring = cm.TorsionalSpring()
spring.body, spring.stiffness = 0, 4.0
model = cm.PhysicalModel()
model.rotating_bodies, model.springs = [body], [spring]
rotor = cm.RotatingBodyState()
rotor.angle = 1
state = cm.PhysicalState()
state.rotating_bodies = [rotor]
state = cm.evolve_step(model, state, 1).state
assert abs(state.rotating_bodies[0].angle - math.cos(2)) < 1e-5
try:
    cm.evolve_step(model, state, -1)
except ValueError:
    pass
else:
    raise AssertionError("negative interval accepted")
state = cm.evolve_step(model, state, .1, cm.PhysicalInputs(), cm.SymplecticEuler()).state
assert state.time == 1.1
print("Python object definitions, evolution, physics observations, integrator selection and failure contracts passed")

antik = cm.Antikythera()
assert len(antik.gears) == 35 and len(antik.model.rotating_bodies) == 20
assert len(antik.model.pin_and_slots) == 1
loads = cm.PhysicalInputs()
torques = [0.] * 20
torques[antik.drive] = -1e-5
loads.rotating_torques = torques
result = cm.evolve_step(antik.model, antik.initial_state, 1, loads)
assert result.state.rotating_bodies[0].angle > 0
assert result.diagnostics.constraint_residual < 1e-10
assert antik.initial_state.rotating_bodies[0].angle == 0
assert {d.name for d in antik.dials} == {'sun', 'moon', 'carrier', 'metonic', 'games', 'callippic', 'saros', 'exeligmos'}
print('Complete Antikythera object, nonlinear interaction and torque-driven evolution passed')

reading = cm.read_astronomy(antik, result.state)
assert 0 <= reading.illuminated_fraction <= 1
assert 0 <= reading.solar_longitude < 360
assert 0 <= reading.lunar_longitude < 360
assert abs(reading.calendar_days - cm.dial_turns(antik, result.state, "sun") * 365.2422) < 1e-12
assert cm.lunar_phase_name(reading.phase)
print('Astronomical observations and lunar phase exposed through Python passed')
