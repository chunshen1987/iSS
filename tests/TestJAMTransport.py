"""Exercise JAM event streaming and disk output in every enabled sampler."""

import gzip
import math
import os
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]
EXE = Path(sys.argv[1]).resolve()
COUNT = struct.Struct("=i")
PARTICLE = struct.Struct("=i9f")


def run(work, mode, *options, supported="3 of 4"):
    result = subprocess.run(
        [str(EXE), str(ROOT / "iSS_parameters.dat"), ".", "surface.dat",
         f"MC_sampling={mode}", "hydro_mode=1", "afterburner_type=3",
         "run_jam_in_memory=1", "jam_duration=100", "jam_max_step=10",
         "regulateEOS=1", "include_deltaf_bulk=0", "include_deltaf_shear=0",
         "y_LB=-0.5", "y_RB=0.5", "randomSeed=1729",
         "number_of_repeated_sampling=3", "microcanonical_patch_energy=200",
         "microcanonical_warmup_steps=1000", "microcanonical_steps_between_events=100",
         f"use_gzip_format={int(mode == 2)}", "use_binary_format=1", *options],
        cwd=work, capture_output=True, text=True, timeout=120,
        env=dict(os.environ, OMP_NUM_THREADS="2"),
    )
    log = result.stdout + result.stderr
    assert result.returncode == 0, log
    assert "JAM processed 3 samples" in log, log
    assert " ecm= 200 " in log
    assert "iSS random seed = 1729, JAM transport seed = 1729" in log
    assert f"JAM supports {supported} selected species" in log
    assert "total number of particle species: 333" in log
    assert (
        "EOS_to_use = 91 uses the SMASH hadron gas. Keeping afterburner_type = 3."
        in log
    )
    assert "JAM HRG EOS tables are unavailable. Using regulateEOS = 0." in log
    assert "Read in pure HRG EoS table" not in log
    assert not list(work.glob("fort.*")) and not (work / "OSCAR.DAT").exists()
    assert not list(work.glob("samples_*.dat"))


def check_output(path):
    data = path.read_bytes()
    events = []
    if path.suffix == ".gz":
        data = gzip.decompress(data)
        rows = iter(data.splitlines())
        for _ in range(3):
            count = int(next(rows))
            events.append([tuple(map(float, next(rows).split())) for _ in range(count)])
        assert next(rows, None) is None
    else:
        offset = 0
        for _ in range(3):
            count, = COUNT.unpack_from(data, offset)
            offset += COUNT.size
            events.append([PARTICLE.unpack_from(data, offset + i * PARTICLE.size)
                           for i in range(count)])
            offset += count * PARTICLE.size
        assert offset == len(data)
    assert all(events)
    assert all(len(p) == 10 and all(map(math.isfinite, p)) for event in events for p in event)
    assert any(0. < p[2] < 100. for event in events for p in event)
    return data


with TemporaryDirectory() as dirname:
    work = Path(dirname)
    music_input = (ROOT / "tests/music_input_14").read_text()
    (work / "music_input").write_text(
        music_input.replace("EOS_to_use 14", "EOS_to_use 91")
    )
    tables = work / "iSS_tables"
    tables.mkdir()
    for name in ("bin_tables", "pdg-JAM.dat", "z_exp_m_z.dat"):
        (tables / name).symlink_to(ROOT / "iSS_tables" / name)
    chosen = tables / "chosen_particles_JAM.dat"
    chosen.write_text((ROOT / "iSS_tables" / chosen.name).read_text())
    surface = (ROOT / "tests/testViscousOneFluidCell3.dat").read_text().split()
    surface[0], surface[4] = "1", "24"
    (work / "surface.dat").write_text(" ".join(surface) + "\n")
    run(work, 4, supported="326 of 326")
    check_output(work / "particle_samples.bin")
    (work / "particle_samples.bin").unlink()

    # Keep the all-mode and replay checks small, and exercise ID filtering.
    chosen.write_text("111\n211\n-211\n999999999\n")
    surface[4] = "120"
    (work / "surface.dat").write_text(" ".join(surface) + "\n")
    for mode in range(1, 6 if sys.argv[2] == "ON" else 5):
        run(work, mode)
        output = work / ("particle_samples.gz" if mode == 2 else "particle_samples.bin")
        data = check_output(output)
        if mode == 4:
            run(work, mode)
            assert check_output(output) == data
        output.unlink()

    run(work, 4, "use_binary_format=0", "use_gzip_format=0")
    assert not list(work.glob("particle_samples.*"))
    surface[4] = "0"
    (work / "surface.dat").write_text(" ".join(surface) + "\n")
    run(work, 4)
    assert (work / "particle_samples.bin").read_bytes() == struct.pack("=3i", 0, 0, 0)

print("JAM streaming, last-interaction output, and fixed-seed replay passed.")
