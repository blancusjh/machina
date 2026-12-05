"""Torque-driven Antikythera experiment; no graphics or prescribed gear angles."""
import csv
import math
import sys
import classical_mechanics as cm

mechanism = cm.Antikythera()
state = mechanism.initial_state
loads = cm.ForceSystem()
loads = cm.ForceSystem([], [cm.Torque(mechanism.drive, cm.Vec3(0, 0, -1e-5), cm.Vec3())])
out = csv.writer(sys.stdout)
out.writerow(['time_s', 'calendar_days', *[d.name + '_turns' for d in mechanism.dials], 'energy_J', 'residual_m', 'solar_longitude_deg', 'lunar_longitude_deg', 'illuminated_fraction', 'lunar_phase'])
for sample in range(601):
    values = [d.sign * state.hinged(d.body).angle / math.tau for d in mechanism.dials]
    astronomy = cm.read_astronomy(mechanism, state)
    out.writerow([state.time, 365.2422 * values[0], *values, cm.total_energy(mechanism.model, state), 0 if sample == 0 else result.diagnostics.constraint_residual, astronomy.solar_longitude, astronomy.lunar_longitude, astronomy.illuminated_fraction, cm.lunar_phase_name(astronomy.phase)])
    if sample < 600:
        result = cm.evolve(mechanism.model, state, 1/60, loads)
        state = result.state
