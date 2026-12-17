# ChimeraX LocalSTA

Quick local subtomogram averaging inside ChimeraX. Give it one open tomogram and particles
that already have reasonable orientations: an ArtiaX particle list open in ChimeraX, or a
STAR file. It aligns each particle in a small
neighbourhood of its STAR pose against a reference, averages, and repeats for 2–3
iterations. Each average is saved with a new number and opened as soon as it is ready.

- **Reference:** a map you choose, or, by default, the plain average of the particles at
  their STAR poses.
- **Quick by design:** plain averages (no missing-wedge correction in the output), no
  half-maps, ±12° search in 3° steps, 3 iterations.
- **Light:** numpy only, CPU only. Runs in the background, so ChimeraX stays usable.

## Install

In the ChimeraX command line:

```
devel install /path/to/ChimeraX-LocalSTA
```

Then restart ChimeraX, or run `toolshed reload installed`.

## Use: Tools › Volume Data › LocalSTA

1. Open the tomogram, and the particles if you use ArtiaX. Optionally open a reference map.
2. In the panel:
   - **Particles:** pick an open ArtiaX particle list, or *STAR file...* and browse to one;
   - **Tomogram:** pick the tomogram;
   - **Reference:** pick a map, or leave it at *None* to start from the particles' own average.
3. Check the **pixel sizes** (see below), then press **Run**. A progress bar shows each
   step, and **Stop** ends the run.

**Pixel sizes.** Choosing the particles and tomogram fills in two values, each showing where
it came from, and both can be edited:

- **Tomogram voxel size:** from the map.
- **Particle pixel size:** the pixel size of the particle coordinates. It comes from:
  - for ArtiaX lists, the list's pixel size. ArtiaX uses 1 Å unless it was set when the
    list was opened, and the panel notes when that default is in use;
  - for STAR files, `rlnTomoTiltSeriesPixelSize`, else `rlnImagePixelSize`, else the
    voxel size;
  - not needed (the field is greyed out) for RELION 5's centred coordinates in Å.

  **= voxel size** sets it to the tomogram's voxel size, for coordinates picked on this
  tomogram.

Below them, a live check says how many particles fall inside the tomogram and the range of
voxels they occupy. It warns if many fall outside, or if they bunch into a small corner,
which is what a pixel size of 1 Å instead of, say, 14 Å looks like. Edited values are kept
until you choose different particles or a different tomogram.

**ArtiaX particle lists.** LocalSTA uses the poses exactly as ArtiaX shows them. That works
for any format ArtiaX opened (RELION, Dynamo, PEET, Artiatomi, ...) and includes particles
you moved, rotated or deleted there. With *Displayed particles only* (on by default),
particles hidden in ArtiaX are left out. The refined poses are written as a one-block STAR
file (`rlnCoordinateX/Y/Z` in tomogram voxels, RELION angles), which ArtiaX can open again.
For RELION lists, ArtiaX's rotations are the same matrices LocalSTA uses, so nothing is
converted.

Outputs go next to the tomogram, numbered after any that are already there:

| File | Contents |
|---|---|
| `tomo1_ave001.mrc` | Average at the STAR poses (only when no reference was chosen) |
| `tomo1_ave002.mrc` + `.star` | After iteration 1, with the poses that produced it |
| `tomo1_ave003.mrc` + `.star` | After iteration 2 |
| ... | |

The saved averages are low-passed by the *Average filter* (30 Å by default). This is
separate from the 40 Å alignment low-pass, and doesn't change the alignment.

A second run continues the numbering (`tomo1_ave005.mrc`, ...), so nothing is overwritten.
Each new average is opened, and the previous ones from that run are hidden. An average from
one run can be chosen as the reference for the next.

The same from the command line:

```
localsta #1 particles #3                      # an ArtiaX particle list
localsta #1 star particles.star
localsta #1 star particles.star reference #2 iterations 2 angStep 4
```

## Parameters

| Panel / keyword | Default | Meaning |
|---|---|---|
| Particles / `particles` | — | An open ArtiaX particle list |
| Displayed particles only / `displayedOnly` | on | ArtiaX lists: skip particles hidden in ArtiaX |
| STAR file / `star` | — | RELION 4/5, Warp, or a simple one-block STAR file (instead of `particles`) |
| Reference / `reference` | none | Map used as the first reference; else the STAR-pose average |
| rlnTomoName / `tomoName` | — | Which tomogram, if the STAR holds several |
| Box size / `box` | 48 | Cube edge in voxels (after binning); about 1.5–2× the particle |
| Binning / `bin` | 1 | Integer binning of the tomogram before cutting cubes |
| Mask diameter / `diameter` | 70% of box | Soft spherical mask for alignment (Å) |
| Alignment low-pass / `lowpass` | 40 Å | Highest resolution used for alignment |
| Average filter / `avgLowpass` | 30 Å | Low-pass of the saved averages: pick from the list or type a value; *None* (or `avgLowpass 0`) saves them unfiltered |
| Angular search / `angRange` | ±12° | Search radius around each particle's orientation |
| Angular step / `angStep` | 3° | Step of the search grid (4° is about twice as fast) |
| Shift search / `shiftRange` | ±2 voxels | Search radius for the position |
| Iterations / `iterations` | 3 | |
| Missing wedge / `wedge`, `minTilt`, `maxTilt` | on, −60…60° | Compare only measured frequencies when aligning (tilt axis along Y) |
| Particle pixel size / `coordPixelSize` | detected | Pixel size of the particle coordinates (STAR files; ArtiaX lists in the panel) |
| Tomogram voxel size | from the map | Panel only: overrides the tomogram's voxel size |

## STAR files

Three layouts are read, and written back in the same layout:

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
- **Output:**
  - New angles are always written.
  - If the input had origin columns, the coordinates are kept and the origins updated, as
    RELION expects.
  - If it had none (simple files), the coordinates themselves are moved, so the file stays
    in the same simple layout.
  - Every other column (`rlnHelicalTubeID`, `rlnTomoName`, ...) is kept as is.
  - Particles too close to the tomogram edge are skipped and keep their input values.
  - Each `<tomogram>_aveNNN.star` holds the poses that produced `<tomogram>_aveNNN.mrc`.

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

## Method

1. Cut a cube around each particle at the nearest voxel; the remainder is the starting
   shift. Normalise each cube using its edge, apply the soft mask, and compute its Fourier
   transform once.
2. The reference is the chosen map, resampled to the run's grid, or the plain average at the
   STAR poses.
3. For each particle, score every rotation on a cubic grid of rotation vectors around its
   orientation (±12° in 3° steps: 257 rotations), together with all shifts within the
   shift range at once:
   - the score is a cross-correlation over the frequencies the particle measured (its
     missing wedge), up to the alignment low-pass, normalised for each rotation;
   - all rotations are first scored at half resolution, and the 10 best again at full
     resolution;
   - a parabolic step refines the shift below one voxel.
4. The new reference is the plain average of the particles turned back by their new poses
   (no missing-wedge correction). Repeat.

## Tests (synthetic data, see `tests/`)

A tomogram with 306 copies of an asymmetric 300 Å object at 10 Å/voxel, a ±60° missing
wedge, noise at 3× the signal's standard deviation, and STAR poses perturbed by about 2°
(median) and 1 voxel. Default settings, no reference:

| | STAR poses | After LocalSTA | True poses |
|---|---|---|---|
| Shift error (median) | 1.06 voxel | 0.40 voxel | 0 |
| Average vs truth, CC 35–60 Å | 0.675 | 0.784 | 0.808 |
| Average vs truth, CC 25–35 Å | 0.050 | 0.133 | 0.156 |

`tests/synthetic_slices.png` shows the maps. The average ends up close to the one from
perfect poses. The median angle error doesn't improve (1.9° to 2.6°): a 3° grid can't place
orientations more finely than about 1.5°, and at this noise about 2° is the most the data
allow anyway.

The same results come out of all three STAR layouts, and with a reference chosen. Writing a
STAR file and reading it back reproduces the poses exactly.

**Speed** on 2 CPU cores, box 48, 3 iterations:
- 100 particles at 10 Å/voxel: about 6 s.
- 306 particles at 14 Å/voxel: about 30 s.

Cost grows with the number of rotations and with (box × voxel size / low-pass)³. More cores
are faster. While a run is going, the ChimeraX window was never blocked for more than
0.05 s in the panel test.

## Caveat: averaging without half-maps can sharpen noise

When particles are aligned to their own average, noise can line up and look like structure.
On a tomogram of pure noise, 3 iterations raised the RMS of the 35 Å average 1.6×. With
real signal this effect is small. To guard against it:

- keep the search ranges small and the number of iterations low;
- compare the starting average (`_ave001`) with the last one;
- for a control, run the same settings on random positions in the same tomogram.

The output has no missing-wedge correction. If all particles share similar orientations
(filaments lying in the ice plane, for example), the average shows the wedge as elongation
along Z.

## Running the tests

```
cd tests
python synthetic.py /tmp/lsta --npart 100          # also: --format relion4|simple, --reference truth
python synthetic.py /tmp/lsta_noise --pure-noise
python mock_chimerax.py /tmp/lsta                  # panel, command and ArtiaX input, offscreen Qt (needs PyQt6)
```

## Licence

MIT (see `LICENSE`). Change it before publishing if you prefer another licence.
