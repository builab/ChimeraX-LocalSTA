# ChimeraX LocalSTA

Quick local subtomogram averaging inside ChimeraX. Give it one open tomogram and particles
that already have reasonable orientations: an ArtiaX particle list (all of it, or only the
selected particles) or a STAR file. It aligns each particle in a small neighbourhood of its
pose against a reference for a few iterations and writes the average as an MRC file named
after the particles used. The usual workflow is: select a group of particles, Run, select
another group, Run, and compare the averages.

- **Reference:** a map you choose, or, by default, the plain average of the particles at
  their current poses.
- **Quick by design:** plain averages, no half-maps, ±12° search in 4° steps, 2 iterations.
- **Symmetry:** point groups (Cn, Dn, T, O, I, in RELION's axes) or helical symmetry,
  imposed on every average. Optional missing-wedge-compensated average for the written map.
- **Light:** numpy only, CPU only. Runs in the background, so ChimeraX stays usable.

![LocalSTA panel](tests/panel.png)

## Install

1. Install ArtiaX first (LocalSTA depends on it): **Tools › More Tools...**, or
   `toolshed install ArtiaX` in the ChimeraX command line.
2. Get LocalSTA: `git clone https://github.com/builab/ChimeraX-LocalSTA`, or download the
   ZIP from GitHub and unpack it.
3. In the ChimeraX command line, give the folder that contains `bundle_info.xml` and
   `pyproject.toml` (not `src/`, and not the outer folder of a nested ZIP download):

   ```
   devel clean /path/to/ChimeraX-LocalSTA
   devel install /path/to/ChimeraX-LocalSTA
   ```

   Put the path in quotes if it contains spaces.
4. Restart ChimeraX. `toolshed list` should show ChimeraX-LocalSTA with the version in
   `bundle_info.xml`.

`bundle_info.xml` and `pyproject.toml` describe the same bundle: ChimeraX uses
`bundle_info.xml` when it is there. If you change the version or dependencies, change both.

Help pages for the panel and the command are included: *Help* in the panel's context menu,
or `help localsta`. LocalSTA depends on ArtiaX (`ChimeraX-ArtiaX`); STAR files can also be
used directly.

## Use: Tools › General › LocalSTA

1. Open the tomogram and the particles in ArtiaX. Optionally open a reference map.
2. In the panel:
   - **Particles:** pick the ArtiaX list, or *STAR file...* and browse to one;
   - **Selected particles only:** use just the particles selected in ArtiaX;
   - **Tomogram:** pick the tomogram;
   - **Reference:** pick a map, or leave it at *None*.
3. Check the **pixel sizes** (below) and the **Name**, then press **Run**. **Average only**
   averages the particles at their current poses without aligning (symmetry and missing
   wedge compensation still apply; `_noalign` is added to the name; `iterations 0` in the
   command).

**Output.** `<name>.mrc` is written to ChimeraX's **current directory** (change it with
`cd`). It is low-passed by the Average filter and not opened in ChimeraX. *Keep iterations*
also writes `<name>_it0.mrc` (the starting average), `_it1.mrc`, ....

**Names** are suggested from the tomogram, the selection and the particle count, and update
as you change the selection:

| Particles | Name |
|---|---|
| all | `tomo1_all1184` |
| a selection | `tomo1_sel412` |
| a selection, particles with `rlnHelicalTubeID` | `tomo1_tubes1-3_n412`, `tomo1_tubes2+7_n120` |

Type over the suggestion to use your own name; it is kept until you clear it. An existing
file is never overwritten: `_2`, `_3`, ... is added.

**Run record.** Every finished run adds a line to `<tomogram>_localsta_runs.tsv` in the same
directory: date, name, file, particle count, source, selection, tubes, reference, pixel
sizes and all parameters. It opens in any spreadsheet. The Log also shows how many particles
fall inside the tomogram and which voxels they span.

**Pixel sizes.** Choosing the particles and tomogram fills in both values; hover over a
field to see where its value came from, and edit if needed:

- **Voxel size (Å):** from the tomogram; 14 Å if its header says 1 Å (not set).
- **Particle pixel (Å):** the pixel size of the particle coordinates (origins). It comes
  from:
  - for ArtiaX lists, the list's pixel size. ArtiaX uses 1 Å unless it was set when the
    list was opened; LocalSTA then uses 14 Å instead (also in the command);
  - for STAR files, `rlnTomoTiltSeriesPixelSize`, else `rlnImagePixelSize`, else the
    voxel size;
  - not needed (greyed out) for RELION 5's centred coordinates in Å.

  For coordinates picked on this tomogram, it equals the voxel size.

If the particles fall outside the tomogram or bunch into a corner, the Log warns: check the
pixel sizes. Edited values are kept until you choose different particles or a different
tomogram.

The same from the command line:

```
localsta #1 particles #3 selectedOnly true            # selected particles of ArtiaX list #3
localsta #1 particles #3 name outer_A keepIterations true
localsta #1 star particles.star reference #2 iterations 2 angStep 4
localsta #1 particles #3 symmetry C9 wedgeCompensation false
localsta #1 particles #3 helical true rise 82 twist -0.62 centralZ 50
```

## Parameters

| Panel / keyword | Default | Meaning |
|---|---|---|
| Particles / `particles` | — | An open ArtiaX particle list |
| Selected particles only / `selectedOnly` | off | ArtiaX lists: only the selected particles |
| STAR file / `star` | — | RELION 4/5, Warp, or a simple one-block STAR file (instead of `particles`) |
| Particle pixel (Å) / `coordPixelSize` | detected | Pixel size of the particle coordinates |
| Voxel size (Å) / `voxelSize` | from the map | Overrides the tomogram's voxel size |
| Reference / `reference` | none | Map used as the first reference; else the average at the starting poses |
| Name / `name` | suggested | Output name: `<name>.mrc` |
| Keep iterations / `keepIterations` | off | Also write `<name>_itN.mrc` |
| Box size (voxels) / `box` | 48 | Cube edge after binning; about 1.5–2× the particle |
| Binning / `bin` | 1 | Integer binning of the tomogram before cutting cubes |
| Mask diameter / `mask` | 0.70 | Soft spherical alignment mask, as a fraction of the box |
| Align low-pass (Å) / `lowpass` | 40 | Highest resolution used for alignment |
| Average filter (Å) / `avgLowpass` | 30 | Low-pass of the written average; *None* / `0` for unfiltered |
| Iterations / `iterations` | 2 | 0: average only, no alignment |
| Search ± (°) / `angRange` | 12 | Search radius around each particle's orientation |
| Step (°) / `angStep` | 4 | Step of the search grid (3° is about twice as slow: 257 rotations instead of 123) |
| Shift ± (voxels) / `shiftRange` | 2 | Search radius for the position |
| Missing wedge, tilt (°) / `wedge`, `minTilt`, `maxTilt` | on, −60…60 | Compare only measured frequencies when aligning (tilt axis along Y) |
| Symmetry / `symmetry` | C1 | Typed as in RELION: `C4`, `C9`, `D2`, `T`, `O`, `I` (= `I2`; also `I1`, `I3`, `I4`). With Helical: Cn around the helix axis |
| Helical / `helical` | off | Also impose helical symmetry (axis along Z) |
| Rise (Å) / `rise` | — | Helical: rise per subunit (fixed, not refined) |
| Twist (°) / `twist` | — | Helical: twist per subunit; positive = right-handed (RELION) |
| Central Z (%) / `centralZ` | 50 | Helical: part of the box along the axis used to impose the symmetry |
| Missing wedge compensation / `wedgeCompensation` | on | Weight the written average by how many particles measured each frequency |
| — / `tomoName` | — | Command only: which tomogram, if a STAR file holds several |

## STAR files

Three layouts are read:

| Layout | Positions | Pixel size of the coordinates |
|---|---|---|
| RELION 5 | `rlnCenteredCoordinateX/Y/ZAngst` (Å from the tomogram centre) | — |
| RELION 4 | `rlnCoordinateX/Y/Z` in tilt-series pixels, optics table | `rlnTomoTiltSeriesPixelSize` |
| Simple (one `data_` block, as written by the `starfile` package) | `rlnCoordinateX/Y/Z` in tomogram pixels | `rlnImagePixelSize` column (per particle) |

`coordPixelSize` overrides the pixel size in all cases. If none is found, the tomogram's voxel
size is used. The tomogram must cover the same field as the coordinates (same centre), but
may be binned differently: positions are converted through Å. If most particles fall
outside the tomogram, a warning names the likely cause.

Conventions follow RELION's own tomography code:

- **Orientations:** `rlnAngleRot/Tilt/Psi`. When present, they are combined with
  `rlnTomoSubtomogramRot/Tilt/Psi` as A = A_subtomogram · A_particle.
- **Shifts:** `rlnOriginX/Y/ZAngst` (or `rlnOriginX/Y/Z` in pixels). They are subtracted after
  rotating by the subtomogram orientation.
- Particles too close to the tomogram edge are skipped (the Log says how many).
- Refined poses are not written back: the output is the average only.

**Check that the first average looks right.** A wrong convention shows up as a blurred blob,
not as an error message.

If the tilt range is asymmetric and results look worse than expected, try swapping the signs
(`minTilt -60 maxTilt 54` instead of `minTilt -54 maxTilt 60`). Tomogram handedness
conventions differ between programs.

### Filaments (e.g. doublet microtubules)

Particles picked every repeat along a filament overlap, which is fine. Keep the shift search
below half the repeat, or particles can slide onto their neighbour's repeat. For an 8 nm
(about 83 Å) repeat at 14 Å per voxel, half the repeat is about 3 voxels; the default of
±2 voxels is safe.

### Symmetry

Type the symmetry as in RELION's symmetry box (any order: `C4`, `C13`, `D6`, `I3`;
lower case is fine). Point groups follow RELION: Cn about Z, Dn adds a 2-fold about X, and
T, O and I use RELION's axes, so a map refined in RELION with `--sym C9` lines up with a
LocalSTA average made with symmetry C9. Groups with mirrors (Cs, Dnh, ...) are refused.

Tick *Helical* to add helical symmetry, as in RELION's helical refinement: the axis is Z,
and the symmetry box then gives the Cn symmetry around the helix axis (C1 for none). The
rise and twist are used as given (not refined), and only the central part of the box along
Z (50% by default) is used, as in RELION's `--helical_z_percentage`. The symmetry goes into the default name (`tomo1_all412_C9`,
`tomo1_tubes1-3_n90_helical`); C1 adds nothing. *Missing wedge compensation* (on by default)
adds `_mw` (`tomo1_all412_C9_mw`).

The symmetry is imposed on each reference, and on the given reference too. The search stays
local, so each particle keeps its own symmetry copy.

### Missing wedge compensation

On by default. Unticked, the written average is the plain average, and frequencies inside
some particles' wedges come out weaker. Ticked, each Fourier component is divided by the number of
particles that measured it, so the wedge no longer shows as elongation along Z when
particles share orientations (filaments lying in the ice plane, for example). With
point-group symmetry, each particle is counted once per symmetry copy, so the copies fill
each other's wedges. Components measured by fewer than 30% of the particles are divided by
30% of them, rather than by their own count, so a handful of noisy measurements is not
amplified to full strength. Frequencies no particle measured stay empty.

Only the written maps are compensated; alignment always uses plain references. It is worth
ticking with many particles or with symmetry. It costs one extra pass over the particles per
symmetry copy (C9, 120 particles, box 48: about 10 s on 2 cores).

In the synthetic test with filament-like orientations (particles lying in the plane with
similar psi), compensation raised the CC with the truth at 60–200 Å from 0.89 to 0.96 and at
35–60 Å from 0.60 to 0.62. At 25–35 Å it fell from 0.10 to 0.08: the plain average quietly
down-weights the poorly measured directions, which helps a correlation but leaves the map
anisotropic. With random orientations the two averages are about the same.

## Method

1. Cut a cube around each particle at the nearest voxel; the remainder is the starting
   shift. Normalise each cube using its edge, apply the soft mask, and compute its Fourier
   transform once.
2. The reference is the chosen map, resampled to the run's grid, or the plain average at the
   STAR poses.
3. For each particle, score every rotation on a cubic grid of rotation vectors around its
   orientation (±12° in 4° steps: 123 rotations), together with all shifts within the
   shift range at once:
   - the score is a cross-correlation over the frequencies the particle measured (its
     missing wedge), up to the alignment low-pass, normalised for each rotation;
   - all rotations are first scored at half resolution, and the 10 best again at full
     resolution;
   - a parabolic step refines the shift below one voxel.
4. The new reference is the plain average of the particles turned back by their new poses,
   with the symmetry imposed. Repeat.
5. The written map is that average, or the missing-wedge-compensated one, low-passed to the
   average filter.

## Benchmark (real data)

Tomogram T_202_ts_003 at 14 Å/voxel, 557 particles, C1, box 64, mask 0.8, search ±12° in
4° steps, shift ±2 voxels, 2 iterations, in ChimeraX:

| Missing wedge compensation | Time |
|---|---|
| off | 435 s |
| on (`_mw`) | 441 s |

Compensation adds only a few seconds and gives the better average with this many particles.

## Tests (synthetic data, see `tests/`)

A tomogram with 306 copies of an asymmetric 300 Å object at 10 Å/voxel, a ±60° missing
wedge, noise at 3× the signal's standard deviation, and STAR poses perturbed by about 2°
(median) and 1 voxel. No reference:

| | STAR poses | Default (2 iterations, 4°) | 3 iterations, 3° | True poses |
|---|---|---|---|---|
| Shift error (median) | 1.06 voxel | 0.42 voxel | 0.40 voxel | 0 |
| Average vs truth, CC 35–60 Å | 0.675 | 0.787 | 0.784 | 0.808 |
| Average vs truth, CC 25–35 Å | 0.050 | 0.129 | 0.133 | 0.156 |
| Time (2 cores) | | 9.6 s | 13.7 s | |

`tests/synthetic_slices.png` shows the maps. The average ends up close to the one from
perfect poses. The median angle error doesn't improve (1.9° to about 2.6°): a 3–4° grid
can't place orientations more finely than about 1.5–2°, and at this noise about 2° is the most the data
allow anyway.

The same results come out of all three STAR layouts, and with a reference chosen. Writing a
STAR file and reading it back reproduces the poses exactly.

**Speed** on 2 CPU cores, box 48, default settings: 306 particles at 10 Å/voxel take about
10 s. Time grows with the number of particles, so averaging 564 takes about twice as long as
300. About half of it goes into the averages (one at the start and one per iteration), the
rest into the search, which grows with the number of rotations and with
(box × voxel size / low-pass)³. More cores
are faster. While a run is going, the ChimeraX window was never blocked for more than
0.05 s in the panel test.

## Caveat: averaging without half-maps can sharpen noise

When particles are aligned to their own average, noise can line up and look like structure.
On a tomogram of pure noise, 3 iterations raised the RMS of the 35 Å average 1.6×. With
real signal this effect is small. To guard against it:

- keep the search ranges small and the number of iterations low;
- tick *Keep iterations* and compare the starting average (`_it0`) with the last one;
- for a control, run the same settings on random positions in the same tomogram.

With *Missing wedge compensation* turned off, if all particles share similar orientations
(filaments lying in the ice plane, for example), the average shows the wedge as elongation
along Z.

## Running the tests

```
cd tests
python synthetic.py /tmp/lsta --npart 100          # also: --format relion4|simple, --reference truth
python synthetic.py /tmp/lsta_noise --pure-noise
python synthetic.py /tmp/lsta_c3 --npart 150 --symmetry C3 --orient filament --wedge-average
python mock_chimerax.py /tmp/lsta                  # panel, names, run record, command, ArtiaX selection; offscreen Qt (needs PyQt6)
```

## Licence

GNU General Public License, version 3 or later (see `LICENSE`).
