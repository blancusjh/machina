"""Run with PYTHONPATH=build python3 python/experiment.py > output/experiment.csv."""
import classical_mechanics as cm

train = cm.demonstration_train()
state = train.initial_state
inputs = cm.ForceSystem()
inputs = cm.ForceSystem([], [cm.Torque(train.drive, cm.Vec3(0, 0, .0001), cm.Vec3())])
print("time,input_angle,compound_angle,output_angle,energy")
for _ in range(121):
    print(",".join(map(str, [state.time, *[b.angle for b in state.bodies[1:]],
                              cm.total_energy(train.model, state)])))
    state = cm.evolve(train.model, state, 1 / 60, inputs).state
