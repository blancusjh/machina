"""Verify the executable's physical observations and audible output together."""
import csv
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import wave

executable = str(Path(sys.argv[1]).resolve())

with tempfile.TemporaryDirectory(prefix="mechanics-acoustics-") as temporary:
    directory = Path(temporary)

    def run(name, *options):
        wav = directory / f"{name}.wav"
        observations = directory / f"{name}.csv"
        subprocess.run(
            [executable, "--duration", ".5", "--output", str(wav),
             "--csv", str(observations), *options], check=True,
            capture_output=True, text=True)
        with wave.open(str(wav)) as audio:
            assert audio.getnchannels() == 1
            assert audio.getsampwidth() == 2
            assert audio.getframerate() == 48000
            assert audio.getnframes() == 24000
            samples = struct.unpack("<24000h", audio.readframes(24000))
        with observations.open() as stream:
            rows = [{key: float(value) for key, value in row.items()}
                    for row in csv.DictReader(stream)]
        assert len(rows) == len(samples)
        return rows, samples

    base, samples = run("brass")
    assert any(samples), "an excited plate must be audible"
    first_pressure = next(i for i, row in enumerate(base) if row["pressure_Pa"] != 0)
    assert abs(base[first_pressure]["receiver_time_s"] - (.1 + 1/343)) < 1/48000
    assert all(sample == 0 for sample in samples[:first_pressure])
    for sample, row in zip(samples, base):
        # Fixed playback gain; physical pressure remains in Pa in the CSV.
        assert abs(sample - row["pressure_Pa"] * 100 * 32767) <= .500001
        assert math.isclose(row["receiver_time_s"] - row["source_time_s"],
                            1/343, abs_tol=2e-14)

    after_pulse = [row["mechanical_energy_J"] for row in base
                   if row["source_time_s"] > .1005]
    assert all(next_energy <= energy * (1 + 1e-10)
               for energy, next_energy in zip(after_pulse, after_pulse[1:]))
    assert after_pulse[-1] < after_pulse[0], "free vibration must dissipate"

    doubled, _ = run("double-impulse", "--impulse", ".00002")
    quiet, quiet_samples = run("quiet", "--impulse", "0")
    lower_gain, lower_samples = run("lower-gain", "--gain", "50")
    for row, stronger, silent, quieter, sample, lower_sample in zip(
            base, doubled, quiet, lower_gain, samples, lower_samples):
        assert math.isclose(stronger["pressure_Pa"], 2*row["pressure_Pa"], abs_tol=2e-15)
        assert math.isclose(stronger["mechanical_energy_J"],
                            4*row["mechanical_energy_J"], abs_tol=2e-20)
        assert silent["pressure_Pa"] == silent["mechanical_energy_J"] == 0
        assert quieter == row, "playback gain must not alter physical state"
        assert abs(2*lower_sample - sample) <= 1
    assert all(sample == 0 for sample in quiet_samples)

    invalid = subprocess.run([executable, "--modes", "4"], capture_output=True)
    assert invalid.returncode != 0
    invalid = subprocess.run([executable, "--sample-rate", "8000"], capture_output=True)
    assert invalid.returncode != 0, "unresolved modes must be rejected"

print("PASS physical CSV, retarded onset, WAV gain, energy decay, impulse scaling and silence")
