# Parts by others

## Open Aerodynamics

The engine and 16 sections are a copy of [Open Aerodynamics](https://github.com/kursatkara/open-aerodynamics) by Kursat Kara, version 1.0.0 (text and
figures CC BY 4.0, code MIT).

## Pen: ml-to-genai by Sabit Ekin

`src/shared/ink-shapes.js` is taken unchanged from [ml-to-genai](https://github.com/sabit-ekin/ml-to-genai) (`js/ink-shapes.js`).
In `src/shared/ink.js`, the outline of a stroke (`ribbon`, `samples`) and the rules that tell the Pencil, a finger and the palm apart
follow `js/ink.js` of the same project, and so do the two taps for the eraser. The idea of notes and slides that can both be written on comes from there too,
and so does the toolbox that is dragged to an edge of the window (`src/shared/reader.js`). The panel for questions and errors (`src/shared/ask.js`)
follows its `js/feedback.js`: the place of a reader, the selected text, the way back after signing in, and the theme.

MIT License. Copyright (c) Sabit Ekin

Permission is hereby granted, free of charge, to any person obtaining a
copy of this software and associated documentation files (the "Software"),
to deal in the Software without restriction, including without limitation
the rights to use, copy, modify, merge, publish, distribute, sublicense,
and/or sell copies of the Software, and to permit persons to whom the
Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
DEALINGS IN THE SOFTWARE.

## Space Shuttle O-ring data

`ORINGS` in `src/shared/logit.js` and the tables in `tools/notebooks/logistic-regression.py` and `tools/notebooks/trees-and-clusters.py`: joint temperature at launch and thermal distress of the field-joint O-rings for the
23 flights before Challenger whose boosters were recovered. Facts from the *Report of the Presidential Commission on the Space Shuttle Challenger Accident*, 1986, volume 1,
chapter VI (a publication of the United States government), in the form studied by S. R. Dalal, E. B. Fowlkes and B. Hoadley, “Risk analysis of the space shuttle: Pre-Challenger prediction
of failure,” *Journal of the American Statistical Association* 84, 1989, https://doi.org/10.1080/01621459.1989.10478858.

## Airfoil self-noise data

`notebooks/data/airfoil_self_noise.dat`, and `src/shared/noise.js` made from it: T. F. Brooks, D. S. Pope and M. A. Marcolini,
*Airfoil Self-Noise*, UCI Machine Learning Repository, https://doi.org/10.24432/C5VW2C, CC BY 4.0. The values are unchanged.
The JavaScript file has the rows grouped by test. `airfoil_noise_split.csv` lists the tests with the part that this course gives them.

## Photograph of shock waves

`notebooks/data/t38-shocks.png`: two T-38 airplanes in supersonic flight, made visible by the schlieren method. NASA image ACD21-0016-003, credit NASA, J. T. Heineck and
N. Smith. Works of NASA are generally not protected by copyright in the United States ([media guidelines](https://www.nasa.gov/nasa-brand-center/images-and-media/)). Changed: made gray, cut and made smaller.

`src/shared/pictures.js` holds a copy of 100 x 80 gray pixels of it.

## Handwritten digits (MNIST)

`src/shared/pictures.js`: 20 test images, unchanged, and three small networks trained on the training images (`tools/make-digits.py`). MNIST is by Y. LeCun and C. Cortes, derived from data of NIST,
[CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/) as stated by [Keras](https://keras.io/api/datasets/mnist/). **The images keep this license.** The notebook `convolutional-networks` downloads the data and does not contain them,
except for the few images in its figures.

## Turbofan engines (C-MAPSS)

`src/shared/fleet.js` and `notebooks/data/turbofan-fd001.npz`: made from the set FD001 of the [C-MAPSS jet engine simulated data](https://data.nasa.gov/dataset/cmapss-jet-engine-simulated-data) of NASA, by A. Saxena and K. Goebel.
The page of the data names no license. Works of NASA are generally not protected by copyright in the United States. Cite: A. Saxena, K. Goebel, D. Simon and N. Eklund, "Damage propagation modeling for aircraft engine
run-to-failure simulation", PHM 2008, [doi:10.1109/PHM.2008.4711414](https://doi.org/10.1109/PHM.2008.4711414). Changed: only the 14 sensors that vary, as numbers of 32 bits; `fleet.js` has only one wear value for each flight and the errors
of our own models (`tools/make-fleet.py`). The source files had the sha256 sums given in that program.

## Classic data in the sections on the SVD and on least squares

- `notebooks/data/bearings.csv`, and the bearing values in `src/shared/classics.js`: made from "IMS Bearings", Center for Intelligent Maintenance Systems, University of Cincinnati,
  given to the public by the [NASA Prognostics Center of Excellence](https://catalog.data.gov/dataset/ims-bearings) (the run of February 2004). One value, the size of the vibration, for each bearing
  and time, as reduced by J. Prosise ([Machine-Learning](https://github.com/jeffprosise/Machine-Learning)). Changed: rounded to 5 decimals.
- `src/shared/vibration.js` and `notebooks/data/bearing-vibration.npz`: single records of the same tests ("IMS Bearings", see above), read from the raw files, of which there is a copy on
  [GitHub](https://github.com/RicardoPSLopes/IMS-DATASET). Changed: a few records and spectra of about a thousand, readings as whole millivolts, the sampling rate given as 20 480 Hz and not as 20 kHz
  (the section on spectra says why). The mean size of all 984 records agrees with `bearings.csv`. `tools/make-vibration.py` writes both files.
- `src/shared/f16.js`, `notebooks/data/f16-vibration.npz`, the photograph `src/photos/fourier-and-spectra.jpg` and the two figures of the F-16 in the section on spectra: made from J. P. Noël and
  M. Schoukens, *F-16 Aircraft Benchmark Based on Ground Vibration Test Data*, 4TU.ResearchData, https://doi.org/10.4121/12954911, [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
  **They keep this license**, not the CC BY 4.0 of the rest. Changed: means of eight periods of the seven tests with a sum of waves, rounded, and spectra of them; the photograph cut. `tools/make-f16.py` writes both files.
- `src/shared/attitude.js` and `notebooks/data/attitude.npz`: made from D. Laidig, M. Caruso, A. Cereatti and T. Seel, *BROAD: A Benchmark for Robust Inertial Orientation Estimation*, Data 6(7), 72, 2021,
  https://doi.org/10.3390/data6070072, data at https://github.com/dlaidig/broad, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changed: 140 s of the trials 12 and 25, means of ten readings, angles in place
  of quaternions, rounded. `tools/make-attitude.py` writes both files.
- The blood samples in `src/shared/classics.js`: ten scores for each of 216 people, calculated from the ovarian cancer set of the FDA-NCI Clinical Proteomics Program Databank. The spectra
  themselves are not in this repository; the notebook loads them.
- The singular values of a picture of Jupiter in `src/shared/classics.js`: from PIA04866, NASA/JPL/Space Science Institute. The notebook loads the picture.
- The heat of cement (13 rows): H. Woods, H. H. Steinour and H. R. Starke, *Industrial & Engineering Chemistry* 24, 1932.
- The faces in the notebook on the SVD (Extended Yale Face Database B, for research) are not in this repository. The cell is switched off, and only a reader who switches it on loads them.

## Libraries and fonts

- [pdf-lib](https://github.com/Hopding/pdf-lib) 1.17.1 (`src/vendor/pdf-lib.min.js`), MIT License: see `src/vendor/pdf-lib-LICENSE.txt`.
- [MathJax](https://www.mathjax.org) 3.2.2 sets the equations when the site is built, Apache License 2.0. Its glyph outlines are in the pages.
  The file `docs/assets/mathjax.js` is its unchanged `tex-svg-full.js`, loaded when a reader opens the list of equations.
- [Source Serif 4](https://github.com/adobe-fonts/source-serif) and [Source Sans 3](https://github.com/adobe-fonts/source-sans) by Adobe
  (`docs/assets/*.woff2`), SIL Open Font License 1.1.

## Comments

[giscus](https://github.com/giscus/giscus) (MIT License) shows the GitHub Discussions of this repository. It is not part of the site: its script is loaded from
giscus.app when a reader opens the panel for questions and errors, and not before.

## Data

NACA 0012 measurements: C. L. Ladson, NASA TM 4074 (1988), and N. Gregory and C. L. O'Reilly, ARC R&M 3726 (1970), from the data
files of NASA's [Turbulence Modeling Resource](https://tmbwg.github.io/turbmodels/naca0012_val.html).

## Logo of Oklahoma State University
`src/shared/osu-logo.png`, in the top bar of every page, is a registered mark of Oklahoma State University. It is the official file (`osu-primary-logo.png`), made
smaller and without its empty margin, and is used with permission. Neither the MIT License nor the CC BY 4.0 license of the site covers it: a copy or a changed version of this site has to leave it out,
unless the university permits its use. Rules: [brand.okstate.edu](https://brand.okstate.edu/branding-guidelines/logos-and-marks/logo-usage-specifications).
