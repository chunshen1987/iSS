# JAM2 particle tables

The sampling list in `iSS_tables/chosen_particles_JAM.dat` contains the
326 signed PDG IDs from JAM2's hydrodynamic hadron table
(`JamParticleData::getSMHadrons()`). This is the light and strange hadron
set used by JAM2 for hydrodynamic particlization. The companion
`iSS_tables/pdg-JAM.dat` contains 216 explicit particle records, which
resolve to 333 signed IDs after iSS generates the antibaryons. The seven
daughter-only IDs are $K_L^0$, $K_S^0$, the photon, and both signs of
the electron and muon.
[JAM2 registry at the iSS pin](https://github.com/ynara305/jam2.0/blob/a8399018b8028e609b327aaf7fe27b413a7ab097/jam2/hadrons/JamParticleData.cxx)

The import uses JAM2's initialized particle database, including the
JAM-added resonances, the JAM constructor's $f_0(980)$ width, and its
correction to the charged $a_0(980)$ kaon channel. Pole masses and
widths are in GeV. The records store $2J+1$, $2I+1$, baryon number,
net strangeness, and electric charge in units of the elementary charge.
A positive kaon flavor ID has $S=+1$. Neutral-kaon mass eigenstates
have no definite strangeness and use zero in the iSS record.

For the iSS vacuum decayer, entries with zero pole width or without
active decay channels use the iSS stable self-channel. The import copies
the positive-weight enabled channels of the finite-width resonances,
uses their native daughter PDG IDs, and normalizes each mother's
branching fractions to unity. JAM2's energy-dependent widths,
kinematic mass limits, and PYTHIA decay matrix elements require the
transport backend. Selecting `afterburner_type=3` loads both JAM tables.
EOS regulation uses the JAM HRG tables in `iSS_tables/EOS_tables/`.

## Verification

- The 326 selected IDs are unique and match the signed expansion of the
  live JAM2 hydrodynamic registry.
- Checked that each daughter resolves, that each baryon daughter appears
  early enough for iSS to construct the conjugate channels, and that
  every decay conserves charge and baryon number. Checked strangeness
  conservation for channels with definite-strangeness daughters, and
  checked branching sums after rounding to 12 decimal places.
- The initial import test loaded both tables in iSS through temporary
  aliases for the standard s95p-v1 filenames. On the one-cell MUSIC
  fixture in chemical equilibrium, with seed 1729 and iSS resonance decays enabled,
  sampling mode 2 yielded 374, 420, and 385 particles and mode 4 yielded
  373, 423, and 378. All six binary events contained registered IDs and
  finite fields. This exercised sampling and the iSS decayer without
  invoking the JAM cascade.

## Reproduce the import

Use JAM2 commit `a8399018b8028e609b327aaf7fe27b413a7ab097` and the
modified PYTHIA 8.244mod2 archive linked in the
[JAM2 README](https://github.com/ynara305/jam2.0#readme). The archive's
SHA-256 is
`aab8093ff201a866d63c0d616331628aadcb790d0faf98cf3e252c149f2a98c6`.

Save the following two snippets as `dump.cpp` and `convert.py` in a
scratch directory. The C++ extractor reads the PYTHIA particle XML and
runs JAM2's hadron registry constructor. The Python converter writes
the two iSS tables.

<details>
<summary>JAM2 registry extractor</summary>

```cpp
#include <iomanip>
#include <set>
#include <jam2/hadrons/JamParticleData.h>
#include <jam2/hadrons/JamStdlib.h>

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    Pythia8::Info info;
    Pythia8::Settings settings;
    Pythia8::Rndm random;
    Pythia8::ParticleData data;
    data.initPtr(&info, &settings, &random, nullptr);
    if (!data.readXML(argv[1])) return 2;
    // JAM::JAM has these two changes relevant to the exported table.
    data.mWidth(9010221, 0.05);
    data.mayDecay(9010221, true);
    auto& corrected = data.findParticle(9000211)->channel(1);
    corrected.product(0, 321);
    corrected.product(1, -311);
    jam2::JamParticleData jam(&data, &random);
    auto* hydro = jam.getSMHadrons();
    std::set<int> selected;
    for (int i = 0; i < hydro->size(); ++i) {
        selected.insert(hydro->getParticle(i)->id());
    }
    const std::map<int, int> isospin{
        {jam2::id_pi, 3}, {jam2::id_light1, 3}, {jam2::id_light0, 1},
        {jam2::id_str, 2}, {jam2::id_nucl, 2}, {jam2::id_nucls, 2},
        {jam2::id_delt, 4}, {jam2::id_delts, 4}, {jam2::id_lambda, 1},
        {jam2::id_lambdas, 1}, {jam2::id_sigma, 3}, {jam2::id_sigmas, 3},
        {jam2::id_xi, 2}, {jam2::id_xis, 2}, {jam2::id_omega, 1}};
    std::cout << std::setprecision(15) << std::boolalpha;
    for (int id = 1; id != 0; id = data.nextId(id)) {
        const auto& item = *data.findParticle(id);
        const bool sample = selected.count(id) != 0;
        const int baryon = item.baryonNumberType() / 3;
        const int strange = baryon ? -item.nQuarksInCode(3) :
            (sample && jam.pid(id) == jam2::id_str ? 1 : 0);
        std::cout << "P " << id << ' ' << std::quoted(item.name()) << ' '
                  << std::quoted(item.name(-id)) << ' ' << item.m0() << ' ' << item.mWidth() << ' '
                  << item.spinType() << ' ' << baryon << ' ' << strange << ' ' << item.chargeType() / 3
                  << ' ' << item.hasAnti() << ' ' << item.mayDecay() << ' '
                  << (sample ? isospin.at(jam.pid(id)) : 1) << ' ' << sample << '\n';
        for (int j = 0; j < item.sizeChannels(); ++j) {
            const auto& channel = item.channel(j);
            std::cout << "D " << channel.onMode() << ' ' << channel.bRatio();
            for (int k = 0; k < channel.multiplicity(); ++k) std::cout << ' ' << channel.product(k);
            std::cout << '\n';
        }
    }
}
```

</details>

<details>
<summary>iSS table converter</summary>

```python
from decimal import Decimal
from pathlib import Path
import shlex
import sys

class Particle:
    def __init__(self, fields):
        (pid, self.name, self.anti_name, self.mass, self.width, spin, baryon,
         strange, charge, anti, decay, isospin, selected) = fields
        self.pid = int(pid)
        self.spin = int(spin)
        self.baryon = int(baryon)
        self.strange = int(strange)
        self.charge = int(charge)
        self.isospin = int(isospin)
        self.has_anti = anti == 'true'
        self.selected = selected == 'true'
        self.decays = decay == 'true' and Decimal(self.width) > 0
        self.channels = []

registry, destination = map(Path, sys.argv[1:])
particles = {}
for line in registry.read_text().splitlines():
    if line.startswith('P '):
        item = Particle(shlex.split(line)[1:])
        particles[item.pid] = item
    elif line.startswith('D ') and item.selected and item.decays:
        _, mode, weight, *products = line.split()
        weight = Decimal(weight)
        if mode != '0' and weight > 0:
            assert mode == '1', (item.pid, mode)
            children = tuple(map(int, products))
            assert 2 <= len(children) <= 5, (item.pid, children)
            item.channels.append((weight, children))

sample = {pid for pid, item in particles.items() if item.selected}
records = sample | {abs(child) for pid in sample
                    for _, children in particles[pid].channels
                    for child in children}
available = records | {-pid for pid in records if particles[pid].has_anti}

# Daughter records must precede any baryon that needs them when iSS builds its
# conjugate channels. Mesons can refer to later records.
def order(pid):
    return (bool(particles[pid].baryon), Decimal(particles[pid].mass), pid)

remaining = sorted(records, key=order)
written = set()
table = []
while remaining:
    for index, pid in enumerate(remaining):
        item = particles[pid]
        deps = {abs(child) for _, children in item.channels for child in children}
        if not item.baryon or deps <= written:
            break
    else:
        raise ValueError(f'Circular baryon dependencies among {remaining}')
    remaining.pop(index)
    written.add(pid)
    for _, children in item.channels:
        assert set(children) <= available, (pid, children)
        for field in ('baryon', 'charge', 'strange'):
            if field == 'strange' and {130, 310}.intersection(children):
                continue  # Weak eigenstates carry no definite strangeness.
            assert getattr(item, field) == sum(
                getattr(particles[abs(child)], field) * (1 if child > 0 else -1)
                for child in children
            ), (pid, field, children)
    signs = (pid, -pid) if item.has_anti and not item.baryon else (pid,)
    conjugate = lambda child: -child if particles[abs(child)].has_anti else child
    for signed in signs:
        sign = 1 if signed > 0 else -1
        name = item.name if sign == 1 else item.anti_name
        assert not any(c.isspace() for c in name), name
        channels = item.channels or [(Decimal(1), (pid,))]
        total = sum(weight for weight, _ in channels)
        table.append(f'{signed:9} {name:>20} {item.mass:>12} {item.width:>12}'
                     f' {item.spin:2} {item.baryon:2} {sign * item.strange:2}  0  0'
                     f' {item.isospin:2} {sign * item.charge:2} {len(channels):3}')
        for weight, children in channels:
            daughters = list(children if sign == 1 else map(conjugate, children))
            daughters.extend([0] * (5 - len(children)))
            table.append(f'{signed:9} {len(children):3} {weight / total:.12f}'
                         + ''.join(f' {child:9}' for child in daughters))

chosen = [signed for pid in sorted(sample, key=lambda pid: (Decimal(particles[pid].mass), pid))
          for signed in ((pid, -pid) if particles[pid].has_anti else (pid,))]
(destination / 'chosen_particles_JAM.dat').write_text(''.join(f'{pid}\n' for pid in chosen))
(destination / 'pdg-JAM.dat').write_text('\n'.join(table) + '\n')
print(f'{len(chosen)} selected IDs, {len(available)} resolved IDs, '
      f'{len(records - sample)} additional daughter types')
```

</details>

From the scratch directory, set `jam`, `pythia`, and `iss_root` to
the absolute paths of the JAM2 checkout, extracted PYTHIA source, and
iSS checkout, respectively. The build command uses Bash and GNU
linker section garbage collection.

```bash
g++ -std=c++17 -O0 -ffunction-sections -fdata-sections \
    -I"$jam" -I"$pythia/include" dump.cpp \
    "$jam"/jam2/hadrons/{JamParticleData,ParticleTable,Baryons,Mesons,DecayWidth}.cxx \
    "$pythia"/src/{ParticleData,Settings,Info,Basics,PythiaStdlib}.cc \
    -Wl,--gc-sections -o dump
./dump "$pythia/share/Pythia8/xmldoc/ParticleData.xml" > registry.txt
mkdir -p out
python3 convert.py registry.txt out
diff -u "$iss_root/iSS_tables/chosen_particles_JAM.dat" out/chosen_particles_JAM.dat
diff -u "$iss_root/iSS_tables/pdg-JAM.dat" out/pdg-JAM.dat
```

## Reproduce the sampler smoke tests

Run this with `iss_root` set to an iSS checkout with a built `iSS.e`.
The command selects JAM directly and exercises the iSS decayer.

```bash
work=$(mktemp -d /tmp/iss-jam-table-smoke.XXXXXX)
mkdir "$work/iSS_tables"
ln -s "$iss_root/iSS_tables/bin_tables" "$iss_root/iSS_tables/z_exp_m_z.dat" "$work/iSS_tables/"
ln -s "$iss_root/iSS_tables/pdg-JAM.dat" "$iss_root/iSS_tables/chosen_particles_JAM.dat" "$work/iSS_tables/"
ln -s "$iss_root/tests/music_input_14" "$work/music_input"
awk '{$5=120; print}' "$iss_root/tests/testViscousOneFluidCell3.dat" > "$work/surface.dat"
cd "$work"
export OMP_NUM_THREADS=2
for mode in 2 4; do
    "$iss_root/iSS.e" "$iss_root/iSS_parameters.dat" . surface.dat \
        afterburner_type=3 run_jam_in_memory=0 hydro_mode=1 \
        regulateEOS=1 include_deltaf_bulk=0 \
        include_deltaf_shear=0 bulk_deltaf_kind=1 randomSeed=1729 \
        y_LB=-0.5 y_RB=0.5 sample_upto_desired_particle_number=0 \
        number_of_repeated_sampling=3 use_binary_format=1 use_gzip_format=0 \
        perform_decays=1 "MC_sampling=$mode" > "mode-$mode.log" 2>&1
    mv particle_samples.bin "mode-$mode.bin"
done
printf '%s\n' "$work"
```
