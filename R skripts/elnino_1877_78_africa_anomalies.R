### Plots Poster

# Serafina Heiter and Viviane Meier
# Climatology III
# HS2026

library(ncdf4)
library(maps)
library(abind)

## --- Read and prepare the data ---

data_temp <- nc_open("ModE-RA_ensmean_temp2_abs_1420-2009.nc")
data_prec <- nc_open("ModE-RA_ensmean_totprec_abs_1420-2009.nc")
data_slp  <- nc_open("ModE-RA_ensmean_slp_abs_1420-2009.nc")

# Temperature
time_temp <- data_temp$dim[[1]]$vals
lon_temp  <- data_temp$dim[[2]]$vals
lat_temp  <- data_temp$dim[[3]]$vals
temp      <- ncvar_get(data_temp, varid = "temp2")
temp2     <- array(temp, dim = c(length(lon_temp), length(lat_temp), 12, length(time_temp)/12))
temp3     <- aperm(temp2, c(1, 2, 4, 3))

# Precipitation
time_prec <- data_prec$dim[[1]]$vals
lon_prec  <- data_prec$dim[[2]]$vals
lat_prec  <- data_prec$dim[[3]]$vals
prec      <- ncvar_get(data_prec, varid = "totprec")
prec      <- prec * 86400 # in mm/day
prec2     <- array(prec, dim = c(length(lon_prec), length(lat_prec), 12, length(time_prec)/12))
prec3     <- aperm(prec2, c(1, 2, 4, 3))

# Sea Level Pressure (SLP)
time_slp  <- data_slp$dim[[1]]$vals
lon_slp   <- data_slp$dim[[2]]$vals
lat_slp   <- data_slp$dim[[3]]$vals
slp       <- ncvar_get(data_slp, varid = "slp")
slp       <- slp / 100 # in hPa
slp2      <- array(slp, dim = c(length(lon_slp), length(lat_slp), 12, length(time_slp)/12))
slp3      <- aperm(slp2, c(1, 2, 4, 3))


## --- DJFM-Mean (December t-1 until March t) ---
temp_djfm_arr <- abind(temp3[,, -(length(time_temp)/12), 12], temp3[,, -1, 1:3], along = 4)
temp_djfm     <- apply(temp_djfm_arr[,,, 1:4], c(1, 2, 3), mean, na.rm = TRUE)

prec_djfm_arr <- abind(prec3[,, -(length(time_prec)/12), 12], prec3[,, -1, 1:3], along = 4)
prec_djfm     <- apply(prec_djfm_arr[,,, 1:4], c(1, 2, 3), mean, na.rm = TRUE)

slp_djfm_arr  <- abind(slp3[,, -(length(time_slp)/12), 12], slp3[,, -1, 1:3], along = 4)
slp_djfm      <- apply(slp_djfm_arr[,,, 1:4], c(1, 2, 3), mean, na.rm = TRUE)

yr_djfm <- c(1422:2008)


## --- Reference and target years ---
ref_years <- c(1840:1869)
ref_idx   <- which(yr_djfm %in% ref_years)

ref_temp  <- apply(temp_djfm[,, ref_idx], c(1, 2), mean, na.rm = TRUE)
ref_prec  <- apply(prec_djfm[,, ref_idx], c(1, 2), mean, na.rm = TRUE)
ref_slp   <- apply(slp_djfm[,, ref_idx], c(1, 2), mean, na.rm = TRUE)

target_years <- c(1873, 1874, 1875, 1876, 1877, 1878)


## --- AFRICA (define coodinates) ---
lon_min <- -25
lon_max <- 55
lat_min <- -40
lat_max <- 40

# Get the indices for Africa
idx_lon_t <- which(lon_temp >= lon_min & lon_temp <= lon_max)
idx_lat_t <- which(lat_temp >= lat_min & lat_temp <= lat_max)

idx_lon_p <- which(lon_prec >= lon_min & lon_prec <= lon_max)
idx_lat_p <- which(lat_prec >= lat_min & lat_prec <= lat_max)

idx_lon_s <- which(lon_slp >= lon_min & lon_slp <= lon_max)
idx_lat_s <- which(lat_slp >= lat_min & lat_slp <= lat_max)

# Grid for Africa 
lon_t_sub <- lon_temp[idx_lon_t]
lat_t_sub <- lat_temp[idx_lat_t]

lon_p_sub <- lon_prec[idx_lon_p]
lat_p_sub <- lat_prec[idx_lat_p]

lon_s_sub <- lon_slp[idx_lon_s]
lat_s_sub <- lat_slp[idx_lat_s]


## --- Colour scales ---
col_temp <- c("#053061", "#2166ac","#4393c3","#92c5de","#d1e5f0","bisque1","burlywood1","brown1","brown3","darkred")

prec_neg <- colorRampPalette(c("#543005", "#8c510a", "#bf812d", "#dfc27d", "#f6e8c3"))(10)
prec_pos <- colorRampPalette(c("#d1e5f0", "#92c5de", "#4393c3", "#2166ac", "#08306b"))(10)
col_prec <- c(prec_neg, prec_pos)

col_slp  <- c("#1b7837", "#7fbc41", "#b8e186", "#e6f5d0", "#f7f7f7", "#fde0ef", "#f1b6da", "#de77ae", "#c51b7d", "#880155")


## --- 1. MAXIMA for Africa (over 6 years) ---
all_anom_temp <- sapply(target_years, function(y) {
  (temp_djfm[idx_lon_t, idx_lat_t, which(yr_djfm == y)] - ref_temp[idx_lon_t, idx_lat_t])
}, simplify="array")

all_anom_prec <- sapply(target_years, function(y) {
  (prec_djfm[idx_lon_p, idx_lat_p, which(yr_djfm == y)] - ref_prec[idx_lon_p, idx_lat_p])
}, simplify="array")

all_anom_slp  <- sapply(target_years, function(y) {
  (slp_djfm[idx_lon_s, idx_lat_s, which(yr_djfm == y)] - ref_slp[idx_lon_s, idx_lat_s])
}, simplify="array")

max_t <- max(abs(all_anom_temp), na.rm = TRUE)
max_p <- max(abs(all_anom_prec), na.rm = TRUE)
max_s <- max(abs(all_anom_slp), na.rm = TRUE)

levs_temp <- max_t * (0:10 - 5) / 5
levs_prec <- max_p * (0:20 - 10) / 10
levs_slp  <- max_s * (0:10 - 5) / 5

## Function for colour scales
plot_colorbar <- function(levs, col_pal, label_text) {
  n <- length(col_pal)
  par(mar = c(5, 4, 1, 4)) 
  image(1:n, 1, matrix(1:n, nrow = n, ncol = 1), col = col_pal, 
        axes = FALSE, xlab = "", ylab = "")
  axis(1, at = 1:(n+1) - 0.5, labels = round(levs, 2), las = 1, cex.axis = 0.75)
  mtext(label_text, side = 1, line = 3.2, cex = 0.85, xpd = TRUE)
}

## --- 2. SUBPLOTS ---

lat_t_rev <- rev(lat_t_sub)
lat_p_rev <- rev(lat_p_sub)
lat_s_rev <- rev(lat_s_sub)

# --- A) Temperature Plot ---
layout(matrix(c(1,2,3, 4,5,6, 7,7,7), nrow = 3, byrow = TRUE), heights = c(2.1, 2.1, 1.2))
for (yr_val in target_years) {
  idx <- which(yr_djfm == yr_val)
  winter_label <- paste0(yr_val - 1, "/", substr(yr_val, 3, 4))
  data_plot <- (temp_djfm[idx_lon_t, idx_lat_t, idx] - ref_temp[idx_lon_t, idx_lat_t])[, rev(1:length(lat_t_sub))]
  
  par(mar = c(2, 2, 2, 1))
  image(lon_t_sub, lat_t_rev, data_plot, col = col_temp, breaks = levs_temp,
        xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max),
        main = paste("DJFM Temp:", winter_label), xlab = "", ylab = "")
  map("world", interior = FALSE, add = TRUE, xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max))
}
plot_colorbar(levs_temp, col_temp, "Temperature Anomaly [K]")

# --- B) Precipitation Plot ---
layout(matrix(c(1,2,3, 4,5,6, 7,7,7), nrow = 3, byrow = TRUE), heights = c(2.1, 2.1, 1.2))
for (yr_val in target_years) {
  idx <- which(yr_djfm == yr_val)
  winter_label <- paste0(yr_val - 1, "/", substr(yr_val, 3, 4))
  data_plot <- (prec_djfm[idx_lon_p, idx_lat_p, idx] - ref_prec[idx_lon_p, idx_lat_p])[, rev(1:length(lat_p_sub))]
  
  par(mar = c(2, 2, 2, 1))
  image(lon_p_sub, lat_p_rev, data_plot, col = col_prec, breaks = levs_prec,
        xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max),
        main = paste("DJFM Precip:", winter_label), xlab = "", ylab = "")
  map("world", interior = FALSE, add = TRUE, xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max))
}
plot_colorbar(levs_prec, col_prec, "Precipitation Anomaly [mm/day]")

# --- C) SLP Plot ---
layout(matrix(c(1,2,3, 4,5,6, 7,7,7), nrow = 3, byrow = TRUE), heights = c(2.1, 2.1, 1.2))
for (yr_val in target_years) {
  idx <- which(yr_djfm == yr_val)
  winter_label <- paste0(yr_val - 1, "/", substr(yr_val, 3, 4))
  data_plot <- (slp_djfm[idx_lon_s, idx_lat_s, idx] - ref_slp[idx_lon_s, idx_lat_s])[, rev(1:length(lat_s_sub))]
  
  par(mar = c(2, 2, 2, 1))
  image(lon_s_sub, lat_s_rev, data_plot, col = col_slp, breaks = levs_slp,
        xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max),
        main = paste("DJFM SLP:", winter_label), xlab = "", ylab = "")
  map("world", interior = FALSE, add = TRUE, xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max))
}
plot_colorbar(levs_slp, col_slp, "Sea Level Pressure Anomaly [hPa]")

par(mfrow = c(1, 1)) # Reset Layout


## --- 3. Plots for 1877/78 Event ---

event_year <- 1878
idx_event  <- which(yr_djfm == event_year)
event_label <- "1877/78"

anom_prec_event <- (prec_djfm[idx_lon_p, idx_lat_p, idx_event] - ref_prec[idx_lon_p, idx_lat_p])[, rev(1:length(lat_p_sub))]
max_p_event     <- max(abs(anom_prec_event), na.rm = TRUE)
levs_prec_event <- max_p_event * (0:20 - 10) / 10

par(mar = c(5, 7, 4, 2) + 0.1)

# Temperature 
filled.contour(
  lon_t_sub, lat_t_rev, (temp_djfm[idx_lon_t, idx_lat_t, idx_event] - ref_temp[idx_lon_t, idx_lat_t])[, rev(1:length(lat_t_sub))],
  levels = levs_temp, col = col_temp,
  xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max),
  key.axes = { 
    axis(4, at = levs_temp, labels = round(levs_temp, 2), las = 1, cex.axis = 0.75) 
    mtext("Temperature Anomaly [K]", side = 4, line = 4.2, las = 0, cex = 0.9, xpd = TRUE)
  },
  plot.axes = { axis(1); axis(2); map("world", interior = FALSE, add = TRUE, xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max)) },
  xlab = "Longitude", ylab = "Latitude",
  main = paste0("DJFM Temperature Anomaly: ", event_label)
)

# Precipitation
filled.contour(
  lon_p_sub, lat_p_rev, anom_prec_event,
  levels = levs_prec_event, col = col_prec,
  xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max),
  key.axes = { 
    axis(4, at = levs_prec_event, labels = round(levs_prec_event, 2), las = 1, cex.axis = 0.75) 
    mtext("Precipitation Anomaly [mm/day]", side = 4, line = 4.2, las = 0, cex = 0.9, xpd = TRUE)
  },
  plot.axes = { axis(1); axis(2); map("world", interior = FALSE, add = TRUE, xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max)) },
  xlab = "Longitude", ylab = "Latitude",
  main = paste0("DJFM Precipitation Anomaly: ", event_label)
)

# SLP
filled.contour(
  lon_s_sub, lat_s_rev, (slp_djfm[idx_lon_s, idx_lat_s, idx_event] - ref_slp[idx_lon_s, idx_lat_s])[, rev(1:length(lat_s_sub))],
  levels = levs_slp, col = col_slp,
  xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max),
  key.axes = { 
    axis(4, at = levs_slp, labels = round(levs_slp, 2), las = 1, cex.axis = 0.75) 
    mtext("Sea Level Pressure Anomaly [hPa]", side = 4, line = 4.2, las = 0, cex = 0.9, xpd = TRUE)
  },
  plot.axes = { axis(1); axis(2); map("world", interior = FALSE, add = TRUE, xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max)) },
  xlab = "Longitude", ylab = "Latitude",
  main = paste0("DJFM Sea Level Pressure Anomaly: ", event_label)
)

