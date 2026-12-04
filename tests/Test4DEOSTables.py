"""Exercise 4D table validation with a small, self-contained grid."""

import struct
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]
EXE = Path(sys.argv[1] if len(sys.argv) > 1 else ROOT / "iSS.e").resolve()
# {version, m_N, Nx, blocks, x0, zB0, zQ0, zS0, dx, dzB, dzQ, dzS, N...},
# then one 3x3 charge map per x node
# (cubic interpolation needs at least 4 points per axis)
GRID = [3., 0.938, 4., 5., -3., -1., -1., -1., 4., 2., 2., 2.,
        4., 4., 4., 4.]
MAPS = [1., 0., 0., 0., 1., 0., 0., 0., 1.] * 4
NODES = 256


def pack(values):
    return struct.pack(f"={len(values)}f", *values)


def header(blocks, maps=MAPS, **changes):
    values = GRID.copy()
    values[3] = blocks
    for index, value in changes.items():
        values[int(index[1:])] = value
    return values + maps


def run(directory, kind=1, *options):
    return subprocess.run(
        [str(EXE), str(ROOT / "iSS_parameters.dat"), ".", "surface.dat",
         "MC_sampling=4", f"bulk_deltaf_kind={kind}",
         "number_of_repeated_sampling=0", "use_binary_format=0",
         "afterburner_type=1", *options],
        cwd=directory, capture_output=True, text=True, timeout=10,
    )


def check_error(result, filename, reason):
    output = result.stdout + result.stderr
    assert result.returncode == 1, output
    assert f"{filename}: {reason}" in output, output


with TemporaryDirectory() as workdir:
    directory = Path(workdir)
    tables = directory / "iSS_tables"
    coefficients = tables / "deltaf_tables/urqmd"
    (tables / "EOS_tables").mkdir(parents=True)
    coefficients.mkdir(parents=True)
    particle_list = "pdg-urqmd_v3.3+.dat"
    (tables / particle_list).symlink_to(ROOT / "iSS_tables" / particle_list)
    (tables / "chosen_particles_urqmd_v3.3+.dat").write_text("211\n")
    music_input = (ROOT / "tests/music_input_14").read_text()
    (directory / "music_input").write_text(
        music_input.replace("EOS_to_use 14", "EOS_to_use 20")
    )
    cell = (ROOT / "tests/testViscousOneFluidCell3.dat").read_text().strip()
    (directory / "surface.dat").write_text(cell + " 0.04 0.0\n")

    # blocks T, P/e, muB, muQ, muS
    eos = tables / "EOS_tables/HRG4D-urqmd_v3.3+.bin"
    valid_eos = pack(header(5) + [0.15]*NODES + [0.2]*NODES + [0.]*3*NODES)
    for payload, reason in (
        (b"", "truncated header"),
        (pack(header(5, h0=1.) + [0.]*5*NODES), "not an HRG4D table"),
        (pack(header(3) + [0.]*3*NODES), "expected 5 blocks"),
        (pack(header(5, h1=0.) + [0.]*5*NODES), "invalid nucleon mass"),
        (pack(header(5, h2=5.) + [0.]*5*NODES),
         "charge maps do not match the e grid"),
        (pack(header(5)[:20]), "truncated charge maps"),
        (pack(header(5, maps=[float("nan")] + MAPS[1:]) + [0.]*5*NODES),
         "invalid charge map"),
        (pack(header(5, h12=1.) + [0.]*5*NODES), "invalid grid origin"),
        (pack(header(5, h13=3.) + [0.]*5*NODES), "invalid grid origin"),
        (pack(header(5, h9=0.) + [0.]*5*NODES), "invalid grid origin"),
        (valid_eos[:-1], "expected 5120 payload bytes, found 5119"),
        (valid_eos + b"\0", "expected 5120 payload bytes, found 5121"),
    ):
        eos.write_bytes(payload)
        check_error(run(directory), eos.name, reason)
    eos.write_bytes(valid_eos)

    for regulate in (0, 1):
        result = run(directory, 20, f"regulateEOS={regulate}",
                     "include_deltaf_bulk=0", "include_deltaf_shear=0")
        assert result.returncode == 0, result.stdout + result.stderr
        assert "Read in deltaf Coeffs for EoS 4D" not in result.stdout

    for shear in (0, 1):
        result = run(directory, 20, f"include_deltaf_bulk={1 - shear}",
                     f"include_deltaf_shear={shear}")
        check_error(result, "HRG4D_22mom_deltafCoeff.bin", "cannot open file")

    for kind, name, count in ((20, "22mom", 6), (21, "CE", 3)):
        table = coefficients / f"HRG4D_{name}_deltafCoeff.bin"
        valid_coefficients = pack(header(count) + [1.]*count*NODES)
        table.write_bytes(valid_coefficients[:-1])
        check_error(run(directory, kind), table.name, "expected ")
        table.write_bytes(pack(header(count, h5=-2.) + [1.]*count*NODES))
        check_error(run(directory, kind), table.name,
                    "grid differs from the EoS table")
        table.write_bytes(pack(header(count, maps=[2.] + MAPS[1:])
                               + [1.]*count*NODES))
        check_error(run(directory, kind), table.name,
                    "grid differs from the EoS table")
        table.write_bytes(pack(header(5) + [1.]*5*NODES))
        check_error(run(directory, kind), table.name,
                    f"expected {count} blocks")
        table.write_bytes(valid_coefficients)
        result = run(directory, kind)
        assert result.returncode == 0, result.stdout + result.stderr
        assert "Done reading deltaf Coeffs." in result.stdout

print("4D table validation checks passed.")
