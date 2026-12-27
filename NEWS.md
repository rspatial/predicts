# version 0.2-3

- `MaxEnt` gains argument `java=TRUE`. With `java=FALSE` a C++ translation of the MaxEnt software is used, such that Java is not needed. See `maxent_quirks.md` in the source code for peculiarities of the software that were kept


# version 0.2-2

- example data `bio.tif` layer `bio9` was an exact copy of `bio1`; it now contains mean temperature of the driest quarter
- `MaxEnt` gains argument `biasfile` [#19](https://github.com/rspatial/predicts/issues/19) by Peter Pothmann
- `divider` and `stripper` have been removed as they are available as `terra::divide` (they are still available as unexported functions predicts:::.divider, and predicts:::.stripper)
- `MaxEnt` failed when providing a single option to `args` [#30](https://github.com/rspatial/predicts/issues/30) by Liang Ren
- `mess` now works when `v` is a SpatVector, and with single-column data.frames [#33](https://github.com/rspatial/predicts/issues/33) by Jeffery Leirness
- `mess<data.frame>` now returns the correct column names with `full=TRUE`, and `NA` instead of `Inf` for rows with only missing values
- `mess` now works with a single row or cell and multiple variables
- fixed wrong lables in biome example data [#29](https://github.com/rspatial/predicts/issues/29) by Jamie M. Kass


# version 0.1

- No news recorded for this and earlier versions
