# MaskDose · Pattern transfer studio

MaskDose is a local image workbench for optical transfer of a mask into a developed resist pattern. Keep an original mask, an intended opening layout, an independently prepared developed-image return and an isolated optical spot on a stated physical pixel grid. Read exposure and development separately, measure the result, and retain a reproducible process finding.

The supplied MD-01 materials are **procedural teaching originals**, not camera, microscope or wafer acquisitions. The forward model is a Gaussian incoherent PSF followed by optional latent-image diffusion and a scalar development threshold. It is an educational pattern-transfer surrogate. It does not implement calibrated semiconductor fabrication, partial coherence, three-dimensional resist chemistry, etch transport or electrical simulation.

## Start

The pinned Python 3.11 image and included Linux wheels install without fetching dependencies. Run `./start.sh` to build and start the independent Compose service. Open [MaskDose](http://127.0.0.1:20773/). `./start.sh stop` removes its container and retains the `maskdose-373_original-library` volume. `MASKDOSE_HOST_PORT` changes the local port for a second instance. Deleting the volume deletes originals and saved findings.

A matching Python 3.11 environment may install `requirements.lock` with `python -m pip install --no-index --find-links=.wheelhouse -r requirements.lock` and run `python -m maskdose.web`. `MASKDOSE_DATA` changes the data directory, `MASKDOSE_HOST` the listener and `PORT` the port. A local development server is used for this single-user offline bench.

## Read a pattern

1. Choose **Open teaching originals**. The original library contains a nominal binary mask, the desired opening, a separate developed teaching image and an isolated spot. Selecting an original displays its native pixels. Click the image to read the original coordinate, transmission and physical position. **Download exact original** retains the imported bytes.
2. Select the nominal mask. Choose **Optical aerial image**, **Exposure and latent dose**, or **Developed resist opening**, then **Measure process**. Optical sigma is in source pixels; defocus and focus scale are in nanometres. Dose and threshold are relative. **Cleared opening** and **Remaining resist** refer to different binary regions of the same development.
3. **Physical critical-dimension section** reads each contiguous supported run on the stated native row. **Target contour displacement** requires the separate target. It reports missing and extra pixels, both directed maximum edge distances and an RGB overlay: red extra, blue missing, green agreement. The numerical archive preserves distance units.
4. **Focus–exposure CD window** samples seven actual focus settings and nineteen dose settings, reporting the section CD criterion at each. A CD acceptance is a metrology result, not a connectivity or electrical certificate. **Mask writer feature screen** gives a local raster distance screen; it is not vector design-rule certification.
5. **Independent developed-image comparison** reads the separate return bytes on the same stated physical grid. **Measured optical spot profile** reads the PSF original, estimates its supported background and measures centroid and two second moments. **Source-linked process section** and **Developed component measurements** provide additional native tables.
6. Enter a name and **Save finding**. Select it under **Saved findings**, **Reopen finding**, then **Reproduce original bytes**. Download the same finding as PNG, CSV or an **Evidence ZIP**. The ZIP contains exact originals, the recipe, report, support and lossless NumPy arrays. **Exchange evidence** verifies original hashes or restores a separate local finding by recalculating its originals.

For an own mask, import a single-frame PNG/JPEG/TIFF image, role, provenance note and nanometre pixel pitch. White transmission is 1, black 0; intermediate gray values are amplitude-free transmission in this surrogate. Alpha less than 255 leaves the source pixel unmeasured. Comparisons require the same native dimensions and physical pitch; MaskDose does not silently rescale or register a different grid. An edited rectangle creates a separate original and keeps its parent digest in the provenance note.

## Ten core image duties

| Core duty | Actual operation | Observable result |
|---|---|---|
| Native transmission inspection | Original mask transmission / image click | Source support, transmission, pixel and nm coordinates |
| Optical spot metrology | Measured optical spot profile | Background-subtracted spot, centroid and x/y sigma |
| Optical projection | Optical aerial image | PSF-convolved relative irradiance and measured support |
| Exposure and diffusion | Exposure and latent dose | Dose-weighted latent image, optional diffusion |
| Resist development | Developed resist opening | Cleared or remaining resist raster and measured objects |
| Critical dimension | Physical critical-dimension section | Native run locations and physical widths |
| Pattern fidelity | Target contour displacement | Missing/extra pixels and two directed edge distances |
| Process latitude | Focus–exposure CD window | Independently calculated focus/dose acceptance grid |
| Mask manufacturing screen | Mask writer feature screen | Local narrow-foreground/background flags |
| Independent return inspection | Independent developed-image comparison | Original-return occupancy difference and measured support |

The explicit additional component report retains the full label map, not just its count. Equal component counts do not imply the same connectivity. The CD chart deliberately states its narrower criterion.

## Image preparation facility

The independent **Image preparation** page at `/prepare` is the complete existing first-party source-image preparation facility, copied byte-for-byte from workspace `solo_39`: `image_lab/`, `templates/prepare.html`, `static/app.js` and `static/style.css`. It provides original image import, crop/rotation, masks, registration, image combination, tone, filtering and exact result downloads. Prepare an own image there, download it, then import that image into the mask library; its transformations are explicit and do not change saved mask originals. No FilmBench negative-development business module was copied.

The backend line report separates this disclosed reused facility from the new `maskdose` modules. Third-party wheels, tests, scripts, front-end files, samples and generated data are excluded from backend effective code. The count script is at `scripts/count_backend.py`.

## Limits

Each imported image is at most 12 MiB, 16–1024 pixels per side and 750,000 pixels total. Evidence ZIPs are at most 32 MiB compressed, 48 MiB expanded and 40 entries. The actual supplied grid is 128 × 96; the measured process window has 133 forward calculations. CPU calculations are synchronous with one web worker. Compose budgets 1.5 CPU and 1 GiB. No performance claim is made for every permitted upper input size.

Optical filtering uses an opaque exterior with support accounting: missing camera data is not normalized into light. Pixels within an incomplete blur footprint remain unmeasured. Area is counted pixel area; contours and dimensions are raster approximations. The local feature screen includes edge-adjacent pixels. The isolated-spot estimate assumes a single positive spot and uses the supported tenth percentile as background. Thresholded independent teaching images contain no real instrument noise model. Binary connection here uses four-neighbour pixels.

Background: [ASML computational lithography](https://www.asml.com/en/products/computational-lithography) describes shaping masks to compensate optical and chemical pattern-transfer effects. That is context for the teaching workbench, not evidence that this simplified model predicts a production process.
