"""Check MUSIC text input with a built iSS executable and no 4D tables."""

import re
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]
EXE = Path(sys.argv[1] if len(sys.argv) > 1 else ROOT / "iSS.e").resolve()
CELL = (ROOT / "tests/testViscousOneFluidCell3.dat").read_text().split()
CHARGED_CELL = CELL + ["0.04", "-0.02"]


def run_surface(directory, mode, rows, eos=20, diffusion=False,
                afterburner=1, regulate=0):
    (directory / "music_input").write_text(
        f"EOS_to_use {eos}\n"
        "Include_Bulk_Visc_Yes_1_No_0 1\n"
        "Include_Rhob_Yes_1_No_0 1\n"
        f"turn_on_baryon_diffusion {int(diffusion)}\n"
        "freeze_surface_in_binary 0\n"
    )
    (directory / "surface.dat").write_text(
        "\n".join(" ".join(row) for row in rows)
    )
    return subprocess.run(
        [str(EXE), "iSS_parameters.dat", str(directory), "surface.dat",
         f"hydro_mode={mode}", f"regulateEOS={regulate}", "MC_sampling=0",
         f"afterburner_type={afterburner}",
         "run_urqmd_in_memory=0", "run_smash_in_memory=0"],
        cwd=ROOT, capture_output=True, text=True, timeout=10,
    )


def check_charges(result, expected):
    assert result.returncode == 0, result.stdout + result.stderr
    charges = re.findall(r"nQ\[\d\] = ([-+\d.eE]+)", result.stdout)
    assert list(map(float, charges)) == expected, result.stdout


def particle_count(output):
    match = re.search(r"total number of particle species: (\d+)", output)
    assert match, output
    return int(match[1])


with TemporaryDirectory() as workdir:
    directory = Path(workdir)
    for mode in (1, 2):
        check_charges(run_surface(directory, mode, [CHARGED_CELL, CHARGED_CELL]),
                      [10000., 4000., -2000.])
        check_charges(run_surface(directory, mode, [CELL], eos=14),
                      [5000., 0., 0.])
        diffusion = ["0.01", "0.02", "0.03", "0.04"]
        check_charges(
            run_surface(directory, mode, [CHARGED_CELL + diffusion],
                        diffusion=True),
            [5000., 2000., -1000.],
        )

        for malformed in (CELL, CELL + ["0.04"], CELL + ["bad", "0"],
                          CHARGED_CELL + ["0"]):
            result = run_surface(directory, mode,
                                 [CHARGED_CELL, malformed, CHARGED_CELL])
            output = result.stdout + result.stderr
            assert result.returncode == 1, output
            assert "surface.dat at line 2: expected 32 numeric columns" in output
            assert "requires nQ and nS after nB" in output

        result = run_surface(directory, mode, [CELL + diffusion],
                             diffusion=True)
        output = result.stdout + result.stderr
        assert result.returncode == 1, output
        assert "surface.dat at line 1: expected 36 numeric columns" in output

    regulation_message = "Regulate local temperature with pure HRG EoS."
    particle_counts = {}
    for afterburner, eos in ((0, 14), (1, 9), (2, 91)):
        result = run_surface(directory, 1, [CELL], eos=eos, afterburner=afterburner)
        check_charges(result, [5000., 0., 0.])
        assert regulation_message not in result.stdout
        assert "Keeping afterburner_type" not in result.stdout
        particle_counts[afterburner] = particle_count(result.stdout)

    for eos, afterburners in ((9, (0, 2)), (91, (0, 1))):
        for afterburner in afterburners:
            result = run_surface(directory, 1, [CELL], eos=eos,
                                 afterburner=afterburner)
            check_charges(result, [5000., 0., 0.])
            assert (
                f"Keeping afterburner_type = {afterburner} and enabling regulateEOS = 1."
                in result.stdout
            )
            assert regulation_message in result.stdout
            assert particle_count(result.stdout) == particle_counts[afterburner]

    for afterburner, eos in ((1, 9), (2, 91)):
        result = run_surface(directory, 1, [CELL], eos=eos,
                             afterburner=afterburner, regulate=1)
        check_charges(result, [5000., 0., 0.])
        assert regulation_message in result.stdout
        assert "Keeping afterburner_type" not in result.stdout

    for eos in (9, 14, 20, 91):
        cell = CHARGED_CELL if eos == 20 else CELL
        charges = [5000., 2000., -1000.] if eos == 20 else [5000., 0., 0.]
        for regulate in (0, 1):
            result = run_surface(directory, 1, [cell], eos=eos,
                                 afterburner=3, regulate=regulate)
            check_charges(result, charges)
            assert particle_count(result.stdout) == 333
            assert regulation_message not in result.stdout
            assert "enabling regulateEOS = 1" not in result.stdout
            assert ("Keeping afterburner_type = 3." in result.stdout) == (
                eos in (9, 91)
            )
            assert ("Using regulateEOS = 0." in result.stdout) == bool(regulate)

    # The final interval of the zero-chemical-potential SMASH HRG table.
    highest_cell = CELL.copy()
    highest_cell[12] = str(1.9995 / 0.197327053)
    check_charges(run_surface(directory, 1, [highest_cell], eos=9, afterburner=2),
                  [5000., 0., 0.])

print("MUSIC text surface checks passed for both hydro modes.")
