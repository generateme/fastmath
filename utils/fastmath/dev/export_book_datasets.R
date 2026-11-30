# Exports the R datasets of the fastmath book into clay/data (CSV with a header row), see clay/data/datasets.edn.
# Run from the repository root: Rscript utils/fastmath/dev/export_book_datasets.R
# Needs the R packages sp and MASS.

out <- function(df, file) write.csv(df, file.path("clay/data", file), row.names = FALSE)

# volcano: 87 x 61 heights (m) of Maunga Whau on a 10 m grid; long form, x along the rows, y along the columns
v <- datasets::volcano
out(data.frame(x = rep(10 * seq_len(nrow(v)), times = ncol(v)),
               y = rep(10 * seq_len(ncol(v)), each = nrow(v)),
               height = as.vector(v)),
    "volcano.csv")

# meuse: 155 topsoil samples of the Meuse flood plain, coordinates in m (RDH), metals in ppm
data(meuse, package = "sp")
out(meuse[, c("x", "y", "cadmium", "copper", "lead", "zinc", "elev", "dist")], "meuse.csv")

# mcycle: 133 accelerations of a simulated motorcycle crash
out(MASS::mcycle, "mcycle.csv")
