"""Check mode 5 surface conversion, conserved quantities, and transport."""

import math
import os
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]
EXE = Path(sys.argv[1]).resolve()
URQMD, SMASH = (option == "ON" for option in sys.argv[2:4])
COUNT = struct.Struct("=i")
PARTICLE = struct.Struct("=i9f")
TAU = 2.0
AREA = 100.0
ETA = 0.7
PION_MASS = 0.138
HBARC = 0.197327053
TEMPERATURE = 0.7301119951 * HBARC


def run(work, *settings):
    result = subprocess.run(
        [str(EXE), str(ROOT / "iSS_parameters.dat"), ".", "surface.dat",
         "MC_sampling=5", "hydro_mode=2", "afterburner_type=2", "regulateEOS=0",
         "include_deltaf_shear=0", "include_deltaf_bulk=0", "randomSeed=1729",
         "microcanonical_patch_energy=200", "microcanonical_warmup_steps=1000",
         "microcanonical_steps_between_events=100", "number_of_repeated_sampling=3",
         *settings],
        cwd=work, capture_output=True, text=True, timeout=150,
        env=dict(os.environ, OMP_NUM_THREADS="2", URQMD_TAB="tables.dat",
                 ISS_SMASH_TABULATIONS=os.environ.get(
                     "ISS_SMASH_TABULATIONS", str(work / "tabulations"))),
    )
    log = result.stdout + result.stderr
    assert result.returncode == 0, log
    return (work / "particle_samples.bin").read_bytes(), log


def events(data):
    offset = 0
    parsed = []
    for _ in range(3):
        count, = COUNT.unpack_from(data, offset)
        offset += COUNT.size
        assert count >= 2
        particles = []
        for _ in range(count):
            particles.append(PARTICLE.unpack_from(data, offset))
            offset += PARTICLE.size
        parsed.append(particles)
    assert offset == len(data)
    return parsed


def pion_gas_energy_density():
    # Simpson quadrature of the equilibrium Boltzmann energy density for
    # three pion charge states with spin degeneracy one.
    step = 0.002
    integral = 0.0
    for index in range(2501):
        p = step * index
        energy = math.hypot(p, PION_MASS)
        weight = 1 if index in (0, 2500) else 2 + 2 * (index % 2)
        integral += weight * p * p * energy * math.exp(-energy / TEMPERATURE)
    return integral * step / (2 * math.pi**2 * HBARC**3)


def check_conservation(data, rapidity_bins):
    energy_per_unit_eta = TAU * AREA * pion_gas_energy_density()
    expected = (
        energy_per_unit_eta * sum(math.cosh(eta) * width for eta, width in rapidity_bins),
        0., 0.,
        energy_per_unit_eta * sum(math.sinh(eta) * width for eta, width in rapidity_bins),
    )
    for event in events(data):
        assert sum({111: 0, 211: 1, -211: -1}[p[0]] for p in event) == 0
        totals = tuple(math.fsum(p[i] for p in event) for i in range(6, 10))
        assert all(abs(a - b) < 3e-5 for a, b in zip(totals, expected)), (totals, expected)
        for pid, mass, t, x, y, z, e, px, py, pz in event:
            assert abs(e**2 - px**2 - py**2 - pz**2 - mass**2) < 2e-6
            assert x == 1.25 and y == -0.5
            assert any(abs(t - TAU * math.cosh(eta)) < 1e-6
                       and abs(z - TAU * math.sinh(eta)) < 1e-6
                       for eta, _ in rapidity_bins)


with TemporaryDirectory() as dirname:
    work = Path(dirname)
    (work / "music_input").symlink_to(ROOT / "tests/music_input_14")
    tables = work / "iSS_tables"
    tables.mkdir()
    for suffix in ("SMASH", "urqmd_v3.3+"):
        name = f"pdg-{suffix}.dat"
        (tables / name).symlink_to(ROOT / "iSS_tables" / name)
        (tables / f"chosen_particles_{suffix}.dat").write_text("111\n211\n-211\n")
    surface = (ROOT / "tests/testViscousOneFluidCell3.dat").read_text().split()
    surface[:5] = map(str, (TAU, 1.25, -0.5, ETA, AREA))
    (work / "surface.dat").write_text(" ".join(surface) + "\n")

    raw, _ = run(work)
    check_conservation(raw, [(ETA, 1.)])
    repeated, _ = run(work)
    assert raw == repeated

    longitudinal, log = run(work, "hydro_mode=1", "eta_s_LB=-1", "eta_s_RB=1",
                            "microcanonical_delta_eta=0.5", "microcanonical_patch_energy=8")
    assert "Patch 2." in log, log
    check_conservation(longitudinal, [(eta, 0.5) for eta in (-0.75, -0.25, 0.25, 0.75)])

    # Keep the transport fixture dilute because all its particles start at
    # the same spacetime point.
    surface[4] = "12"
    (work / "surface.dat").write_text(" ".join(surface) + "\n")
    if URQMD:
        data, log = run(work, "afterburner_type=1", "run_urqmd_in_memory=1",
                        "urqmd_duration=20", "urqmd_max_step=5")
        assert "UrQMD processed 3 samples" in log
        times = [p[2] for event in events(data) for p in event]
        assert all(0. < t <= 20. for t in times) and min(times) < 20.
    if SMASH:
        data, log = run(work, "run_smash_in_memory=1", "smash_end_time=20")
        assert "SMASH processed 3 samples" in log
        assert "Provided 4-momentum" not in log
        times = [p[2] for event in events(data) for p in event]
        assert all(0. < t <= 20. for t in times) and min(times) < 20.

    surface[4] = "0"
    (work / "surface.dat").write_text(" ".join(surface) + "\n")
    data, _ = run(work)
    assert data == COUNT.pack(0) * 3

print("Microcanonical surface conversion, conservation, and enabled transports passed.")
