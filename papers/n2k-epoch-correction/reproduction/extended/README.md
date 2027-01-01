# Extended analyses

Use a working copy after running check.py. The scripts regenerate intermediate results in that copy. Run the commands below from reproduction/. In addition to NumPy and SciPy, install pandas, Matplotlib and pdfplumber. Keep assertions enabled.

## Input files

1. Obtain the journal Tables 2 and 4 as instructed in ../README.md, in input/. For the matrix scripts also place a copy of ment_t2.txt in data/input/.
2. For Fig. 1, the group tests and the sampler, transcribe the 65 HD 79498 measurements from [Robertson et al. (2012), Table 1](https://arxiv.org/abs/1202.0265) to data/input/smith_tull.csv. Use the three headers BJD2450000,v,err in that order. Keep the printed dates (BJD minus 2,450,000) and velocities and uncertainties in m/s, in the order of the paper.
3. For Fig. 3 save [Ment et al. (2018), v1](https://arxiv.org/pdf/1809.01228v1) as ment_arxiv.pdf. Figure coordinates are specific to the PDF identified in extended/inputs.csv. That file lists the SHA-256 values of the inputs used, including historical extracts. CSV serialization can change a digest without changing the science.

## Velocity and figure checks

    python extended/groups.py
    python extended/curves.py ment_arxiv.pdf
    python extended/plots.py
    python extended/plots_zh.py

The first command repeats the 18 ground-velocity tests and 252 grouped comparisons using matched ESA/Gaia/DPAC rows. The other commands extract paths from the PDF, test the correlations and regenerate figures_en/ and figures_zh/. Set N2K_FONT to a Chinese font path outside Windows. With just the two journal tables, the command **python extended/plots.py 2 4 5 6** produces the four figures that do not require the other source files.

## HD 79498

    python extended/prepare.py

This builds six input matrices in extended/mass/data/ from the two RV series and the supplied projected astrometric inputs. The projections include the long-baseline constraints described in Appendix C. The optional extended/matrices.py independently checks the projections when the historical Gaia, HGCA and Hipparcos files in extended/inputs.csv are available. It uses the Gaia epoch VOTable for source 686996756484129664, the matched DR3 and DR4 reference-star samples in Appendix C, the HGCA and Hipparcos catalog rows and intermediate astrometry for HIP 45406. These original extracts are not included. They are unnecessary for prepare.py.

For an optional new sampling run on Linux, change to extended/mass/ and use a C99 compiler.

    cc -std=c99 -O3 -fPIC -shared code/hdraw.c -lm -o code/hdraw.so
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python code/hdsample.py test

The test checks the likelihood and orbital projection and runs a small sampler. The following full calculation is computationally expensive. It uses the original seed order, five batches per model, two model dimensions and six settings.

    python code/hdsample.py 0 5 8192 32 base split season gaia hip tight

Use a fresh output directory. A STOP file in extended/mass/ interrupts the run at the next guard. Each results/hdmc/ archive contains the final orbit parameters, predicted signals, derived quantities and tempering history. The first column of metrics is the inner mass in Jupiter masses. The last row of trace gives the log evidence in column two. Numerical and random trajectories can vary across environments. The ordinary offline checks use the saved samples and need neither a compiler nor a new simulation.
