# Article figure images (not redistributed)

The digitization scripts in `../digitize/` read images of Figs 4 and 5 of Jiang et al. (2024), *Materials* 17(9):2069, doi:10.3390/ma17092069.
The images are not included in this repository. To repeat the digitization, obtain the article from the publisher, save the figure images as

    Jiang2024_Fig4_as_supplied.png   (Fig. 4a-c)
    Jiang2024_Fig5_as_supplied.png   (Fig. 5a-f)

in this folder, and run `python3 ../run_stiffness_analysis.py`. Without the images the digitization step is skipped and the committed raw pixel results (`../digitize/fig*_raw.json`) are used, which gives identical downstream results.
The digitized numbers are estimates read from the figures (see `../README.md`), not the authors' data.
