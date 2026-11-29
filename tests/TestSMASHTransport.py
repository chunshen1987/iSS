"""Exercise SMASH event streaming from each iSS Monte Carlo sampler."""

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
END_TIME = 1000


def run(work, *settings, count=3, seed=1, threads=2):
    args = [
        str(EXE), str(ROOT / "iSS_parameters.dat"), ".", "surface.dat",
        "hydro_mode=1", "regulateEOS=0", "include_deltaf_bulk=0",
        "include_deltaf_shear=0", "bulk_deltaf_kind=1",
        "y_LB=-0.5", "y_RB=0.5", "randomSeed=1",
        "sample_upto_desired_particle_number=0",
        f"number_of_repeated_sampling={count}",
        "afterburner_type=2", "run_smash_in_memory=1", f"smash_end_time={END_TIME}",
        "output_samples_into_files=1", "store_samples_in_memory=0",
        "use_UrQMD_format=1", "use_OSCAR_format=1", "use_binary_format=1",
        *settings,
    ]
    result = subprocess.run(
        args, cwd=work, capture_output=True, text=True, timeout=120,
        env=dict(os.environ, OMP_NUM_THREADS=str(threads),
                 ISS_SMASH_TABULATIONS=str(work / "tabulations")),
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert f"SMASH processed {count} samples" in result.stdout, result.stdout
    assert f"Transporting batch of {count} samples" in result.stdout, result.stdout
    assert f"iSS random seed = 1, SMASH transport seed = {seed}" in result.stdout
    assert not list(work.glob("fort.*"))
    assert not list(work.glob("samples_*.dat"))
    assert not (work / "OSCAR.DAT").exists()
    return result


def check_binary(data, events):
    offset = 0
    saw_before_end = False
    for _ in range(events):
        count, = COUNT.unpack_from(data, offset)
        offset += COUNT.size
        assert count > 0
        for _ in range(count):
            pid, mass, time, *values = PARTICLE.unpack_from(data, offset)
            offset += PARTICLE.size
            assert pid != 0
            assert all(map(math.isfinite, (mass, time, *values)))
            assert 0. < time <= END_TIME, time
            saw_before_end |= time < END_TIME
    assert saw_before_end
    assert offset == len(data)


def check_gzip(data, events):
    lines = iter(data.splitlines())
    saw_before_end = False
    for _ in range(events):
        count = int(next(lines))
        assert count > 0
        for _ in range(count):
            pid, *values = next(lines).split()
            assert int(pid) != 0
            assert len(values) == 9 and all(map(math.isfinite, map(float, values)))
            time = float(values[1])
            assert 0. < time <= END_TIME, values
            saw_before_end |= time < END_TIME
    assert next(lines, None) is None
    assert saw_before_end


with TemporaryDirectory() as workdir:
    work = Path(workdir)
    (work / "music_input").symlink_to(ROOT / "tests/music_input_14")
    tables = work / "iSS_tables"
    tables.mkdir()
    for name in ("bin_tables", "pdg-SMASH.dat", "z_exp_m_z.dat"):
        (tables / name).symlink_to(ROOT / "iSS_tables" / name)
    (tables / "chosen_particles_SMASH.dat").write_text("211\n213\n")
    surface = (ROOT / "tests/testViscousOneFluidCell3.dat").read_text().split()
    surface[4] = "40"
    (work / "surface.dat").write_text(" ".join(surface) + "\n")

    for mode in (1, 2, 3, 4):
        gzip_output = mode == 2
        settings = (f"MC_sampling={mode}", f"use_gzip_format={int(gzip_output)}")
        output = work / ("particle_samples.gz" if gzip_output else "particle_samples.bin")
        run(work, *settings)
        data = output.read_bytes()
        if gzip_output:
            data = gzip.decompress(data)
            check_gzip(data, 3)
            lines = data.splitlines(keepends=True)
            second = 1 + int(lines[0])
            prefix = b"".join(lines[:second + 1 + int(lines[second])])
        else:
            check_binary(data, 3)
            first_count, = COUNT.unpack_from(data)
            second = COUNT.size + first_count * PARTICLE.size
            second_count, = COUNT.unpack_from(data, second)
            prefix = data[:second + COUNT.size + second_count * PARTICLE.size]

        # The second event is sampled in a different sized group and, for
        # mode 4, under a different OpenMP thread count.
        run(work, *settings, "perform_decays=1", count=2, threads=1)
        repeated = output.read_bytes()
        assert (gzip.decompress(repeated) if gzip_output else repeated) == prefix
        output.unlink()

    run(work, "MC_sampling=4", "smash_seed=17", "use_binary_format=0", seed=17)
    assert not list(work.glob("particle_samples.*"))

    (tables / "chosen_particles_SMASH.dat").write_text("211\n")
    # Reduce the proper time so highly boosted particles are emitted by END_TIME.
    surface[0] = "1"
    (work / "surface.dat").write_text(" ".join(surface) + "\n")
    boosted = run(work, "MC_sampling=4", "y_LB=-5", "y_RB=5")
    assert "Provided 4-momentum" not in boosted.stdout + boosted.stderr
    check_binary((work / "particle_samples.bin").read_bytes(), 3)

    surface[4] = "0"
    (work / "surface.dat").write_text(" ".join(surface) + "\n")
    run(work, "MC_sampling=4")
    assert (work / "particle_samples.bin").read_bytes() == struct.pack("=3i", 0, 0, 0)

print("SMASH streaming, output formats, and seed checks passed.")
