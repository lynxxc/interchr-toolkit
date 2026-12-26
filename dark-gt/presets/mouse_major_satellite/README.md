# Preset: mouse major/minor satellite

Mouse centromeres are acrocentric; the major satellite (pericentromeric, ~6 Mb per chromosome) and
minor satellite (centromere core) are near-identical across chromosomes, so Dark-GT runs them as
**aggregate** classes (`resolve = none`): you get total dark-gen tracks and dark-dark class tallies,
but no chromosome-of-origin calls.

## Build the class BED

You need a mouse assembly in which the satellite arrays are actually assembled (a telomere-to-telomere
assembly such as a C57BL/6J T2T build), plus its RepeatMasker annotation (`*.fa.out.gz`):

```bash
python3 presets/mouse_major_satellite/rmsk_to_classes.py genome.fa.out.gz \
    --map GSAT_MM=majorSat --map SYNREP_MM=minorSat --map CENSAT_MC=minorSat \
    --merge-gap 1000 > mouse_sat.classes.bed
```

Then use `presets/mouse_major_satellite/classes.tsv` as the class table. With mm10/mm39 the arrays are
mostly absent (gaps), so dark contacts cannot be called there.

## Mapping tips

* Mapping: the satellites are homogeneous, so retaining hundreds of secondary alignments buys
  nothing; `MB_N=10` (`-N 10 --outn 10`) is enough and much faster.
* Enzyme matters: AT-rich mouse satellite monomers contain almost no GATC/CTAG sites, so MboI/DpnII
  or DdeI libraries capture very few satellite contacts. A 4-cutter with sites inside the monomer
  (e.g. NlaIII, CATG) gives far better coverage. Check your enzyme's cut rate in the satellite
  before interpreting low dark-contact yields.
