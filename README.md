# ChimeraX LocalSTA

Light local subtomogram refinement inside ChimeraX. Give it one tomogram and a STAR file whose
particles already have reasonable orientations. It refines each particle's orientation and
position in a small neighbourhood against the average of the particles themselves, then
opens the average.

- **No external reference.** The starting reference is the average at the STAR poses.
- **No half-maps.** Everything is averaged together; resolution is not estimated.
- **Meant for** tens to a few hundred particles at 30–40 Å, on a laptop CPU. numpy only, no GPU.

## Install

In the ChimeraX command line:

```
devel install /path/to/LocalSTA
```

Alternatively, `devel build /path/to/LocalSTA` makes a wheel in `dist/`, which installs
with `toolshed install /path/to/LocalSTA/dist/ChimeraX_LocalSTA-0.1.0-py3-none-any.whl`.

## Use

```
open tomogram.mrc
localsta #1 star particles.star
```

This writes `particles_localsta_average.mrc` and `particles_localsta.star` next to the STAR
file, and opens the average. ChimeraX stays busy until the run finishes; progress appears in
the Log.

Typical variants:

```
localsta #1 star particles.star box 48 lowpass 40 diameter 300
localsta #1 star particles.star bin 2 box 48 minTilt -54 maxTilt 60
localsta #1 star all_tomos.star tomoName TS_012
```

## Options

| Keyword | Default | Meaning |
|---|---|---|
| `star` | (required) | Particle STAR file (RELION 4/5, Warp, or a simple one-block file) |
| `tomoName` | — | Which `rlnTomoName` to use, if the file holds several tomograms |
| `box` | 64 | Cube edge in voxels (after binning). Use about 1.5–2× the particle diameter |
| `bin` | 1 | Integer binning of the tomogram before cutting cubes |
| `diameter` | 70% of the box | Particle diameter (Å), sets the soft spherical alignment mask |
| `lowpass` | 35 | Alignment low-pass (Å) |
| `angRange` | 5 | Coarse search radius around each STAR orientation (degrees) |
| `angStep` | 2.5 | Coarse angular step (degrees) |
| `fineStep` | angStep / 2.5 | Fine step around the best coarse orientation (degrees) |
| `shiftRange` | 3 | Shift search radius (voxels, after binning) |
| `maxIter` | 5 | Maximum iterations; stops early when poses stop changing |
| `minTilt`, `maxTilt` | −60, 60 | Tilt range, for the missing wedge (tilt axis along Y) |
| `leaveOneOut` | true | Align each particle to the average of all the others |
| `coordPixelSize` | from the STAR | Pixel size of `rlnCoordinateX/Y/Z` and pixel origins |
| `threads` | all cores | Worker threads |
| `output` | `<star>_localsta` | Output prefix |
| `openResult` | true | Open the average when done |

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

**Check that the first average looks right.** A wrong convention shows up as a blurred blob,
not as an error message.

If the tilt range is asymmetric and results look worse than expected, try swapping the signs
(`minTilt -60 maxTilt 54` instead of `minTilt -54 maxTilt 60`). Tomogram handedness
conventions differ between programs.

### Filaments (e.g. doublet microtubules)

Particles picked every repeat along a filament overlap, which is fine. Keep `shiftRange`
below half the repeat, or particles can slide onto their neighbour's repeat. For an 8 nm
(about 83 Å) repeat at 14 Å per voxel, half the repeat is about 3 voxels, so use
`shiftRange 2`.

## Method

1. Cut a cube around each particle at the nearest voxel; the remainder becomes the starting
   shift. Normalise each cube using its edge.
2. Build the reference as the wedge-weighted average of all particles at their current poses.
   It is computed in Fourier space on a 2× oversampled grid, dividing each frequency by the
   number of particles that measured it.
3. Score each particle with a missing-wedge-constrained, band-limited cross-correlation:
   - only frequencies the particle measured are compared;
   - all shifts are scored at once;
   - coarse rotations with whole-voxel shifts first, then fine rotations with quarter-voxel
     shifts, then a parabolic sub-voxel refinement.
4. Update all poses, rebuild the average, and repeat until the median change drops below
   0.5° and 0.5 voxel.

## Validation (synthetic data, see `tests/`)

A tomogram with 306 copies of an asymmetric 300 Å object at 10 Å/voxel, a ±60° missing
wedge, noise at 3× the signal's standard deviation, and STAR poses perturbed by about 2°
(median) and 1 voxel:

| | STAR poses | After LocalSTA | True poses |
|---|---|---|---|
| Shift error (median) | 1.06 voxel | 0.22 voxel | 0 |
| Angle error (median / 90th percentile) | 1.9° / 4.6° | 2.2° / 3.7° | 0 |
| Average vs truth, CC 35–60 Å | 0.665 | 0.776 | 0.801 |
| Average vs truth, CC 25–35 Å | 0.056 | 0.163 | 0.163 |

At this noise level, about 2° is the angular precision the data allow, so the median angle
error doesn't improve. Shifts and the worst orientations do, and the average ends up close
to the one from perfect poses. `tests/synthetic_slices.png` shows the four maps.

Speed: about 12 s per iteration for 306 particles (box 48, 35 Å low-pass) on 2 CPU cores,
45 s in total including the final average. More cores are faster; cost grows with
(box × voxel size / low-pass)³.

## Caveat: averaging without half-maps can sharpen noise

When particles are aligned to their own average, noise can line up and look like structure.
On a tomogram of pure noise, 5 iterations raised the RMS of the 35 Å average 1.7–1.8×, with
or without leave-one-out. (Leave-one-out removes each particle's own contribution, but with
hundreds of particles that is not where the bias comes from.) With real signal this effect
is small. To guard against it:

- keep `angRange` and `shiftRange` small;
- trust runs that converge in 2–3 iterations, and be suspicious of runs that keep moving;
- for a control, run the same command on a STAR file with random positions in the same
  tomogram and compare.

## Tests

```
cd tests
python synthetic.py /tmp/lsta            # signal test; prints the table above
python synthetic.py /tmp/lsta_noise --pure-noise
python synthetic.py /tmp/lsta4 --format relion4   # also: simple
python mock_chimerax.py /tmp/lsta        # the ChimeraX command, with stand-in ChimeraX objects
```

## Licence

MIT (see `LICENSE`). Change it before publishing if you prefer another licence.
