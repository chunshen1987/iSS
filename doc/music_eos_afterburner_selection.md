# MUSIC EOS and afterburner selection

MUSIC EOS 9 uses an UrQMD hadron resonance gas (HRG). EOS 91 uses a SMASH
HRG. When the selected afterburner differs from the MUSIC EOS, iSS warns,
keeps `afterburner_type`, and sets `regulateEOS = 1` for the run.
This also applies when the selected setting is PDG decay. JAM always
uses `regulateEOS = 0` because JAM HRG tables are unavailable. When the
afterburner matches the MUSIC EOS, iSS honors the supplied regulation
setting. The warning names the EOS and the selected afterburner ID.

Regulation takes pressure and temperature from the pure HRG table for the
selected particle list. For these MUSIC EOS modes, the HRG tables have zero
chemical potentials. Their energy and pressure are in GeV/fm³ and
their temperature is in GeV. The existing linear interpolation in energy
density applies. The lookup now uses the single row at each energy in
these tables, including the final energy interval.

## Verification

I built iSS with both backends and ran the MUSIC text and binary surface
regressions, the sampler consistency regression, and the existing
transport tests. The text-surface regression covers all four
mismatched EOS and afterburner combinations, the regulation settings for
matching pairs, and the final interval of the SMASH HRG table.

```sh
cmake --build /tmp/iss-smash-coupled --parallel 2
OMP_NUM_THREADS=2 python3 tests/TestMusicTextSurface.py /tmp/iss-smash-coupled/src/iSS.e
OMP_NUM_THREADS=2 python3 tests/TestMusicBinarySurface.py /tmp/iss-smash-coupled/src/iSS.e
OMP_NUM_THREADS=2 python3 tests/TestSamplerConsistency.py /tmp/iss-smash-coupled/src/iSS.e
ctest --test-dir /tmp/iss-smash-coupled --output-on-failure
```

I also called `read_FOdata::read_in_freeze_out_data` on the one-cell MUSIC
fixture `tests/testViscousOneFluidCell3.dat` for EOS 9 and 91 and for
afterburner IDs 0, 1, and 2. I used the corresponding `tests/music_input_9`
or `tests/music_input_91` and omitted the last column of the surface fixture
because those input files disable baryon density. I set the surface's
energy-density column (column 13) to the desired energy density divided by
ℏc = 0.197327053 GeV·fm. The inputs were 0.3005 and 1.9995 GeV/fm³, the
latter in the final interval of these tables. Matching pairs were run with
regulation enabled explicitly and mismatched pairs with regulation
disabled in the input.

The results for both MUSIC EOS values agreed with independent linear
interpolation of columns 2 and 4 against column 1 of the corresponding
`iSS_tables/EOS_tables/HRGEOS_PST-*.dat` table within 2 × 10⁻⁷ in the
respective pressure and temperature units. All three chemical potentials
were zero. The check used one cell and no stochastic sampling.
