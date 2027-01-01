# Addendum to PREREG_H.md: run on Windows

Written 2026-12-29, before any H proposal in this run is scored. PREREG_H.md, h_arm.py,
hinf_design.py and center.json are unchanged. Tuning, budget, cap and selection are as registered.

1. **Environment.** Windows 11, Python 3.14.6 (reference: Linux, Python 3.12), numpy 2.3.5,
   scipy 1.17.0, MinGW-W64 GCC 8.1.0. H, CD, CF and the reference all run here, so they share
   one platform. Split 0 training scores reproduce the Linux values for LQI-D
   (0.8170398073850078) and the stored HINF4 gain (0.91562246725620) to about 12 digits.
   smoke-linear passes. smoke-main cannot run on Windows (it imports the Unix-only module
   `resource`); it covers the 20-split study, which is not used here.
2. **Synthesis is a local solve.** The same weights can give different gains from different
   starts or platforms. At the center, Linux and Windows gains differ (altitude cost 0.277 for
   the stored Linux gain, 0.251 here). In 48 random weight sets per axis on Windows, the registered
   single-start solve was more than 1% above the best of four starts in 4 of 192 axis solves, and
   gains differed by more than 5% in 49 of 192. Two separate processes gave identical
   gains here for each of the two weight sequences checked. "H-infinity optimal" should therefore not be claimed. The frozen
   gain matrices, not the weights alone, define the designs.
3. **Earlier run.** The same design was also started in a cloud workspace on 2026-12-29. Its
   validation and selection results have not been seen here. This Windows run is the run of
   record; the two must not be compared to pick the better one.
4. **Prior exposure.** The stored HINF4 gain was scored on split 0 training flights before
   tuning, in the cloud and again here as a platform check (training J 0.916, activity
   about 23% above the reference). The draft's CD/CF results on N1/N2 were read. No H result on
   N1 or N2 has been seen, and the evaluator archive has not been opened.
5. **run_split.py** builds the simulator in a fresh temporary folder on each launch so an
   interrupted split can resume. It does not change the calculations.
