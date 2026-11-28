# SMASH 3.4.2 particle table

`iSS_tables/pdg-SMASH.dat` now uses the default SMASH 3.4.2 particle and
decay data. The release export adds eight charm-meson entries and changes
136 pole masses and 142 pole widths among the 400 species selected for
sampling. iSS expands positive-baryon records into baryon and antibaryon
entries at load time. The existing light-flavor selection still contains
exactly 400 signed PDG IDs, so `chosen_particles_SMASH.dat` retains its
current contents and order. [SMASH 3.4.2 release](https://github.com/smash-transport/smash/releases/tag/SMASH-3.4.2)

The release's J/ψ entry has equal branching fractions to electron and muon
pairs. The export omits lepton records, so the table includes the four
referenced charged leptons from the release as stable daughters. There are 434
explicit records and 630 PDG IDs after iSS adds antibaryons.
[SMASH particle definitions](https://github.com/smash-transport/smash/blob/SMASH-3.4.2/input/particles.txt)
[SMASH decay modes](https://github.com/smash-transport/smash/blob/SMASH-3.4.2/input/decaymodes.txt)

## Reproduce the import

Build the `SMASH-3.4.2` tag at commit `d5713070acbd` using the commands in
[the integration report](smash_in_memory_transport.md). From the iSS root,
replace the paths below if the dependency was built elsewhere.

```sh
/tmp/iss-smash-install/smash-3.4.2/bin/smash -q \
  -i /tmp/iss-smash-3.4.2/input/config.yaml \
  -t /tmp/iss-smash-list-comparison/tabulations -x > /tmp/smash-342-dump.log
awk '$1 ~ /^-?[0-9]+$/' /tmp/smash-342-dump.log > /tmp/smash-342-pdg.dat
```

Insert records for PDGs 11, −11, 13 and −13 after the photon record and
its self-channel. Use electron mass 0.000511 GeV and muon mass 0.105 GeV from
the release. Each lepton has zero width and hadronic flavor, spin
degeneracy 2, isospin degeneracy 1, electric charge ±1 in units of the
elementary charge,
and a unit-weight one-particle self-channel as the iSS stability marker.
The remaining records use the stock export's precision. Pole masses and
widths are in GeV, and branching fractions are dimensionless.

## Verification

- Every nonlepton record and decay row matched the release export exactly.
  I also enumerated the initialized default SMASH decay modes through its
  library API. All 2,080 exported unstable-particle channels have two
  daughters in the native tables, their daughter PDGs match in order, and
  branch weights match within the export's rounding of 0.000005.
- Checked that all daughters resolve, every selected ID exists, and baryon
  daughters occur early enough in the table for iSS to construct the
  corresponding antibaryon channels. Branching fractions sum to unity
  within the combined rounding tolerance of their rows.
- Ran the three CTest cases in `/tmp/iss-smash-coupled`. Also ran the full
  updated particle table through legacy sampling and linked SMASH using the
  one-cell MUSIC fixture. With iSS seed 1, mode 2 with iSS decays produced
  25, 34 and 31 hadrons. With mode 4 and linked SMASH, seed 1 inherited
  by the cascade, and end time 100 fm/c, the three final multiplicities were
  24, 20 and 37. All binary records were finite.
- Called iSS's legacy decayer 100 times with a J/ψ at rest and random seed
  1729. It yielded 51 electron pairs and 49 muon pairs. All tested decays
  conserved each four-momentum component within 10⁻⁶ GeV.

Run the following from the iSS repository root to repeat the full-table
smoke runs.

```sh
iss_root="$PWD"
work=$(mktemp -d)
ln -s "$iss_root/iSS_tables" "$work/iSS_tables"
ln -s "$iss_root/tests/music_input_14" "$work/music_input"
awk '{$5=10; print}' tests/testViscousOneFluidCell3.dat > "$work/surface.dat"
cd "$work"
export OMP_NUM_THREADS=2
export ISS_SMASH_TABULATIONS=/tmp/iss-smash-list-comparison/tabulations
for mode in 2 4; do
  if [ "$mode" = 2 ]; then
    set -- perform_decays=1 run_smash_in_memory=0
  else
    set -- run_smash_in_memory=1 smash_end_time=100
  fi
  /tmp/iss-smash-coupled/src/iSS.e "$iss_root/iSS_parameters.dat" . surface.dat \
    afterburner_type=2 hydro_mode=1 regulateEOS=0 include_deltaf_bulk=0 \
    include_deltaf_shear=0 bulk_deltaf_kind=1 randomSeed=1 \
    y_LB=-0.5 y_RB=0.5 sample_upto_desired_particle_number=0 \
    number_of_repeated_sampling=3 use_binary_format=1 "MC_sampling=$mode" "$@"
  mv particle_samples.bin "particle_samples_mode${mode}.bin"
done
```

The hydrodynamic EOS and viscous correction tables retain their original
calibrations. The smoke runs used chemical equilibrium with EOS regulation
and viscous corrections disabled. This checks table compatibility and
transport execution without quantifying changes to production observables.
