# version 0.2-3

- `MaxEnt` now uses a C++ translation of the MaxEnt software by default, such that Java is no longer needed. Use `MaxEnt(..., java=TRUE)` to use the Java software and get the exact same results as before. 
- `MaxEnt` gains argument `fix=TRUE` to correct mistakes in the MaxEnt software, and to run models until they have converged. With `fix=FALSE` the C++ version does the same as the Java software. See `maxent_quirks.md` in the source code for the details
- `MaxEnt` can now use `biasfile` to factor out the sampling bias when fitting the model, with `args="factorbiasout"`, or to debias the averages, with `args="debiasaverages"`. The `data.frame` method gains argument `bias` for this
- `MaxEnt` with `args="allowpartialdata"` now uses presence records that have missing values for some of the variables
- `MaxEnt<SpatRaster>` now stops when using `args="biasfile=..."`, before doing any work, and points to argument `biasfile`
- example data `bio.tif` layer `bio9` was an exact copy of `bio1`; it now contains mean temperature of the driest quarter
- `mess` now works when `v` is a SpatVector, and with single-column data.frames [#33](https://github.com/rspatial/predicts/issues/33), [#34](https://github.com/rspatial/predicts/pull/34) by Jeffery Leirness
- `mess<data.frame>` now returns the correct column names with `full=TRUE`, and `NA` instead of `Inf` for rows with only missing values
- `mess` now works with a single row or cell and multiple variables
- `mess<SpatRaster>` now sorts the reference values only once, which is more efficient when a large raster is processed in blocks [#35](https://github.com/rspatial/predicts/pull/35) by Jeffery Leirness


# version 0.2-2

- `MaxEnt` gains argument `biasfile` [#19](https://github.com/rspatial/predicts/issues/19) by Peter Pothmann
- `divider` and `stripper` have been removed as they are available as `terra::divide` (they are still available as unexported functions predicts:::.divider, and predicts:::.stripper)
- `MaxEnt` failed when providing a single option to `args` [#30](https://github.com/rspatial/predicts/issues/30) by Liang Ren
- fixed wrong lables in biome example data [#29](https://github.com/rspatial/predicts/issues/29) by Jamie M. Kass


# version 0.1

- No news recorded for this and earlier versions
