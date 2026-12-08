##### Monthly Niño-3.4-Index from ModE-RA 2m-temperture
setwd("/Users/serafinaheiter/Desktop/Unibern/Climate_Sciences/Semester1/Climatology3")
library(ncdf4)

# 1. ModE-RA temperature
f1 <- nc_open("ModE-RA_ensmean_temp2_abs_1420-2009nc.nc")
time <- f1$dim[[1]]$vals
lon  <- f1$dim[[2]]$vals
lat  <- f1$dim[[3]]$vals
temp <- ncvar_get(f1, varid = "temp2")   
zeit_einheit <- f1$dim[[1]]$units        
nc_close(f1)

# 2. Dates of each month
start_datum <- as.Date(sub(" .*", "", strsplit(zeit_einheit, " since ")[[1]][2]))
m_total <- as.numeric(format(start_datum, "%Y")) * 12 +
  as.numeric(format(start_datum, "%m")) - 1 + round(time)
jahr  <- m_total %/% 12
monat <- m_total %% 12 + 1
datum <- as.Date(sprintf("%d-%02d-15", jahr, monat))

# 3. Niño-3.4-Box: 5°S-5°N, 170°W-120°W (= 190-240°E)
lon360 <- lon %% 360                     
ilon <- lon360 >= 190 & lon360 <= 240
ilat <- lat >= -5 & lat <= 5
w    <- cos(lat[ilat] * pi / 180)        
roh <- apply(temp[ilon, ilat, , drop = FALSE], 3,
             function(x) weighted.mean(as.vector(x), rep(w, each = nrow(x))))

# 4. Anomalies relative to monthly climatology 1901-1950
basis  <- jahr >= 1901 & jahr <= 1950
klima  <- tapply(roh[basis], monat[basis], mean)
nino34 <- roh - as.numeric(klima[monat])

# 5. Plot Nino 3.4
sel <- datum >= as.Date("1876-01-01") & datum <= as.Date("1879-01-31")
par(mar = c(7, 4, 4, 2))  
plot(datum[sel], nino34[sel], type = "l", lwd = 1.5, xaxt = "n",
     ylim = c(-2.7, 2.7),
     xlab = "", ylab = "Niño-3.4 index (°C)",
     main = "Monthly Niño-3.4 index from ModE-RA 2m temperature, 1876-1879")
abline(h = c(-0.5, 0, 0.5), lty = c(2, 1, 2), col = "grey50")
axis(1, at = datum[sel], labels = month.abb[monat[sel]], las = 2, cex.axis = 0.7)
jan <- datum[sel & monat == 1]
axis(1, at = jan, labels = format(jan, "%Y"), tick = FALSE, line = 3)
title(xlab = "Month", line = 5.5)
legend("topleft", legend = "Niño-3.4", lwd = 1.5, bty = "n")

# 5. Plot: 3 events (Jan-Dec) together
hole <- function(start) {
  i <- which(datum >= as.Date(start))[1]
  nino34[i:(i + 35)]          
}
y_1876 <- hole("1876-01-01")
y_1981 <- hole("1981-01-01")
y_1996 <- hole("1996-01-01")
x <- 1:36

par(mar = c(7, 4, 4, 2))

plot(x, y_1876, type = "l", lwd = 1.5, col = "black", xaxt = "n",
     ylim = c(-2.7, 2.7),
     xlab = "", ylab = "", las = 1,
     main = "Monthly Niño-3.4 index from ModE-RA 2m temperature")
lines(x, y_1981, lwd = 1.5, col = "blue")
lines(x, y_1996, lwd = 1.5, col = "red")
abline(h = c(-0.5, 0, 0.5), lty = c(2, 1, 2), col = "grey50")
mtext("°C", side = 2, line = 3, las = 1)
axis(1, at = x, labels = substr(rep(month.abb, 3), 1, 1), cex.axis = 0.8)
title(xlab = "Month", line = 5.5)
legend("topleft", legend = c("1876-1878", "1981-1983", "1996-1998"),
       col = c("black", "blue", "red"), lwd = 1.5, bty = "n")
par(mar = c(5, 4, 4, 2) + 0.1)

#### Add. South Africa
# South Africa: ca. 35°S-22°S, 16°E-33°E
ilon_sa <- lon360 >= 16 & lon360 <= 33
ilat_sa <- lat >= -35 & lat <= -22
w_sa    <- cos(lat[ilat_sa] * pi / 180)
roh_sa <- apply(temp[ilon_sa, ilat_sa, , drop = FALSE], 3,
                function(x) weighted.mean(as.vector(x), rep(w_sa, each = nrow(x))))
klima_sa <- tapply(roh_sa[basis], monat[basis], mean)
sa_anom  <- roh_sa - as.numeric(klima_sa[monat])

# Plot: Niño-3.4 and South Africa, 1876-1878
sel <- datum >= as.Date("1876-01-01") & datum <= as.Date("1878-12-31")
xs  <- 1:sum(sel)                          
par(mar = c(6, 5, 4, 2))
plot(xs, nino34[sel], type = "l", lwd = 1.5, col = "red", xaxt = "n",
     ylim = c(-2.7, 2.7),
     xlab = "", ylab = "", las = 1,
     main = "Niño-3.4 vs. South Africa (ModE-RA 2m temperature)")
lines(xs, sa_anom[sel], lwd = 1.5, col = "darkgreen")
abline(h = c(-0.5, 0, 0.5), lty = c(2, 1, 2), col = "grey50")
mtext("°C", side = 2, line = 3, las = 1)
axis(1, at = xs, labels = substr(month.abb[monat[sel]], 1, 1), cex.axis = 0.8)
axis(1, at = xs[monat[sel] == 1], labels = jahr[sel][monat[sel] == 1],
     tick = FALSE, line = 1.5, cex.axis = 0.8)
title(xlab = "Month", line = 4)
legend("topleft", legend = c("Niño-3.4", "South Africa"),
       col = c("red", "darkgreen"), lwd = 1.5, bty = "n")
par(mar = c(5, 4, 4, 2) + 0.1)
cat("Korrelation Niño-3.4 vs. Südafrika (1870-1890):",
    round(cor(nino34[sel], sa_anom[sel]), 2), "\n")


##### Regression Nino-3.4 and Precipitation
setwd("/Users/serafinaheiter/Desktop/Unibern/Climate_Sciences/Semester1/Climatology3")
library(ncdf4)
library(maps)
TEMP_DATEI <- "/Users/serafinaheiter/Desktop/Unibern/Climate_Sciences/Semester1/Climatology3/ModE-RA_ensmean_temp2_abs_1420-2009nc.nc"
PREC_DATEI <- "/Users/serafinaheiter/Desktop/Unibern/Climate_Sciences/Semester1/Climatology3/Tot_precipitation.nc"   

# Read NetCDF
lese_modera <- function(datei) {
  nc <- nc_open(datei)
  var  <- names(nc$var)[sapply(nc$var, function(v) v$ndims) >= 3][1]
  dims <- nc$var[[var]]$dim
  dn   <- sapply(dims, function(d) d$name)
  i_lon <- grep("lon", dn, ignore.case = TRUE)[1]
  i_lat <- grep("lat", dn, ignore.case = TRUE)[1]
  i_t   <- grep("time", dn, ignore.case = TRUE)[1]
  arr <- ncvar_get(nc, var, collapse_degen = FALSE)
  arr <- aperm(arr, c(i_lon, i_lat, i_t, setdiff(seq_along(dn), c(i_lon, i_lat, i_t))))
  dim(arr) <- dim(arr)[1:3]                                   
  time  <- dims[[i_t]]$vals
  start <- as.Date(sub(" .*", "", strsplit(dims[[i_t]]$units, " since ")[[1]][2]))
  m_tot <- as.numeric(format(start, "%Y")) * 12 + as.numeric(format(start, "%m")) - 1 + round(time)
  nc_close(nc)
  cat("Read:", datei, "| Variable:", var, "\n")
  list(arr = arr, lon = dims[[i_lon]]$vals %% 360, lat = dims[[i_lat]]$vals,
       jahr = m_tot %/% 12, monat = m_tot %% 12 + 1)
}

# Average over Okt-Mar (season 1877/78 gets year 1878)
saison <- function(werte, jahr, monat) {
  sj <- ifelse(monat >= 10, jahr + 1, jahr)
  ok <- monat %in% c(10, 11, 12, 1, 2, 3)
  m  <- tapply(werte[ok], sj[ok], mean)
  n  <- tapply(werte[ok], sj[ok], length)
  m[n == 6]                                                    
}

# 1. Niño-3.4 from 2m-temperature
tp   <- lese_modera(TEMP_DATEI)
ilon <- tp$lon >= 190 & tp$lon <= 240
ilat <- tp$lat >= -5 & tp$lat <= 5
w    <- cos(tp$lat[ilat] * pi / 180)
roh_t <- apply(tp$arr[ilon, ilat, , drop = FALSE], 3,
               function(x) weighted.mean(as.vector(x), rep(w, each = nrow(x))))
basis  <- tp$jahr >= 1901 & tp$jahr <= 1950
klima  <- tapply(roh_t[basis], tp$monat[basis], mean)
nino34 <- roh_t - as.numeric(klima[tp$monat])
nino_s <- saison(nino34, tp$jahr, tp$monat)
rm(tp)                                                        

# 2. Precipitation South Africa (Only Landpoints of South Africa, Lesotho, Eswatini)
pr <- lese_modera(PREC_DATEI)
ilon <- pr$lon >= 16 & pr$lon <= 33
ilat <- pr$lat >= -35 & pr$lat <= -22
pts  <- expand.grid(lon = pr$lon[ilon], lat = pr$lat[ilat])    
land <- grepl("South Africa|Lesotho|Swaziland|Eswatini",
              map.where("world", ifelse(pts$lon > 180, pts$lon - 360, pts$lon), pts$lat))
cat("Number of grid points South Africa:", sum(land), "\n")
wv <- cos(pts$lat * pi / 180) * land
roh_p <- apply(pr$arr[ilon, ilat, , drop = FALSE], 3, function(x) {
  x <- as.vector(x); ok <- !is.na(x) & wv > 0
  sum(x[ok] * wv[ok]) / sum(wv[ok])
})
prec_s <- saison(roh_p, pr$jahr, pr$monat)
rm(pr)

# 3. Combined seasons 1851-2008, standardize precipitation (1901-1950)
jahre  <- intersect(names(nino_s), names(prec_s))
jahre  <- jahre[as.numeric(jahre) >= 1851]
n_s    <- as.numeric(nino_s[jahre])
p_raw  <- as.numeric(prec_s[jahre])
j      <- as.numeric(jahre)
ref    <- j >= 1901 & j <= 1950
p_s    <- (p_raw - mean(p_raw[ref])) / sd(p_raw[ref])

# 4. statistics
test <- cor.test(n_s, p_s)
fit  <- lm(p_s ~ n_s)
resid_std <- residuals(fit) / sd(residuals(fit))

zeige <- function(sj) {
  i <- which(j == sj)
  cat(sprintf("  %d/%02d: Niño-3.4 = %5.2f °C | Precipitation = %5.2f SD | Rang (driest) = %d von %d | Deviation from regression = %5.2f SD\n",
              sj - 1, sj %% 100, n_s[i], p_s[i], rank(p_s)[i], length(p_s), resid_std[i]))
}
cat("\nCorrelation Niño-3.4 vs. Precipitation South Africa (Okt-Mar, 1850/51-2007/08):\n")
cat("  r =", round(test$estimate, 2), "| p =", signif(test$p.value, 2), "| n =", length(j), "\n\n")
for (sj in c(1877, 1878, 1983, 1998)) zeige(sj)

# 5. Plot
par(mar = c(5, 5, 4, 2))
plot(n_s, p_s, pch = 16, col = "grey60", las = 1,
     xlab = "Niño-3.4 index, Oct-Mar (°C)", 
     ylab = "Precipitation anomaly South Africa, Oct-Mar (SD)",
     xlim = c(-2.3, 3),
     main = "Niño-3.4 vs. South African summer rainfall (ModE-RA, 1850/51-2007/08)")
abline(fit, col = "black", lwd = 1.5)
abline(h = 0, v = 0, col = "grey80", lty = 2)
hervor <- c(1877, 1878, 1983, 1998)
farben <- c("darkorange", "darkred", "blue", "darkgreen")
namen  <- c("1876/77", "1877/78", "1982/83", "1997/98")
for (k in seq_along(hervor)) {
  i <- which(j == hervor[k])
  points(n_s[i], p_s[i], pch = 16, cex = 1.6, col = farben[k])
  text(n_s[i], p_s[i], namen[k], pos = 4, cex = 0.8, col = farben[k])
}
legend("topright", bty = "n", cex = 0.85,
       inset = 0.01,        
       seg.len = 1,         
       x.intersp = 0.5,     
       legend = c("all other seasons", namen, paste0("linear fit (r = ", round(test$estimate, 2), ")")),
       col = c("grey60", farben, "black"),
       pch = c(16, 16, 16, 16, 16, NA), lty = c(NA, NA, NA, NA, NA, 1))
par(mar = c(5, 4, 4, 2) + 0.1)


##### Statistics for East/West component 
library(ncdf4)
library(maps)
nc_file  <- "/Users/serafinaheiter/Desktop/Unibern/Climate_Sciences/Semester1/Climatology3/Tot_precipitation.nc"  
var_name <- "totprec"                                       
std_years <- 1851:2008

# Regions as longitude nd latitude boxes
regions <- list(
  WesternCape = c(lon_min = 17.5, lon_max = 21.5, lat_min = -35.0, lat_max = -31.0),
  SummerRain  = c(lon_min = 24.0, lon_max = 33.0, lat_min = -33.0, lat_max = -22.0)
)
nc <- nc_open(nc_file)
dim_names <- sapply(nc$var[[var_name]]$dim, function(d) d$name)
lon_name  <- dim_names[grepl("^lon", dim_names, ignore.case = TRUE)][1]
lat_name  <- dim_names[grepl("^lat", dim_names, ignore.case = TRUE)][1]
time_name <- dim_names[grepl("time", dim_names, ignore.case = TRUE)][1]
lon  <- as.numeric(ncvar_get(nc, lon_name))   # as.numeric: 1-D-Arrays -> normale Vektoren
lat  <- as.numeric(ncvar_get(nc, lat_name))
time <- as.numeric(ncvar_get(nc, time_name))
time_units <- ncatt_get(nc, time_name, "units")$value

# Convert longitude form 0..360 to -180..180 if necessary
lon180 <- ifelse(lon > 180, lon - 360, lon)

# Region: South Africa 
i_lon <- which(lon180 >= 10 & lon180 <= 40)
i_lat <- which(lat >= -40 & lat <= -15)
start <- rep(1, length(dim_names)); count <- rep(-1, length(dim_names))
start[dim_names == lon_name] <- min(i_lon); count[dim_names == lon_name] <- length(i_lon)
start[dim_names == lat_name] <- min(i_lat); count[dim_names == lat_name] <- length(i_lat)
pr <- ncvar_get(nc, var_name, start = start, count = count, collapse_degen = FALSE)
nc_close(nc)

# Dimensions [lon, lat, time]
keep <- match(c(lon_name, lat_name, time_name), dim_names)
pr   <- aperm(pr, keep)
dim(pr) <- dim(pr)[1:3]
lon_sub <- lon180[min(i_lon):(min(i_lon) + length(i_lon) - 1)]
lat_sub <- lat[min(i_lat):(min(i_lat) + length(i_lat) - 1)]

# Convert time axis in year and month
origin_str <- sub(".*since\\s+", "", time_units)
origin     <- as.Date(substr(origin_str, 1, 10))
unit       <- tolower(sub("\\s+since.*", "", time_units))

if (grepl("^month", unit)) {
  base_m <- as.integer(format(origin, "%Y")) * 12 + as.integer(format(origin, "%m")) - 1
  tot_m  <- base_m + floor(time + 1e-6)
  year   <- tot_m %/% 12
  month  <- tot_m %% 12 + 1
} else {
  fac   <- switch(sub("s$", "", unit), day = 1, hour = 24, minute = 1440, second = 86400,
                  stop("Unknown Time unit: ", time_units))
  dates <- origin + time / fac
  year  <- as.integer(format(dates, "%Y"))
  month <- as.integer(format(dates, "%m"))
}
cat("Time axis:", year[1], "-", month[1], "bis", tail(year, 1), "-", tail(month, 1), "\n") # Control and compare with data set

# Land mask s South Africa + Regions
grid    <- expand.grid(lon = lon_sub, lat = lat_sub)   
country <- map.where("world", grid$lon, grid$lat)
is_sa   <- !is.na(country) & sub(":.*", "", country) %in% c("South Africa", "Lesotho", "Swaziland", "Eswatini")
in_box <- function(b) grid$lon >= b["lon_min"] & grid$lon <= b["lon_max"] &
  grid$lat >= b["lat_min"] & grid$lat <= b["lat_max"]
masks <- lapply(regions, function(b) is_sa & in_box(b))
masks$SouthAfrica_all <- is_sa                       
for (r in names(masks)) cat(sprintf("%-16s %d Gitterzellen\n", r, sum(masks[[r]])))

# Aera weighted regional average per month
w     <- as.numeric(cos(grid$lat * pi / 180))
pr_2d <- matrix(pr, nrow = nrow(grid))               
reg_monthly <- sapply(masks, function(m)
  colSums(pr_2d[m, , drop = FALSE] * w[m], na.rm = TRUE) / sum(w[m]))
reg_monthly <- data.frame(year = year, month = month, reg_monthly)

# Season average
# Season-year: Oct-Dec count towards the next year (Oct 1877 - Mar 1878 -> 1878)
seasonal_mean <- function(df, months, cross_year = FALSE) {
  sel    <- df$month %in% months
  s_year <- df$year[sel] + ifelse(cross_year & df$month[sel] >= 10, 1, 0)
  agg    <- aggregate(df[sel, names(masks)], by = list(year = s_year), FUN = mean)
  n      <- aggregate(df$month[sel], by = list(year = s_year), FUN = length)$x
  agg[n == length(months), ]                         
}
seasons <- list(
  "Oct-Mar (Summer rain)" = seasonal_mean(reg_monthly, c(10:12, 1:3), cross_year = TRUE),
  "JJA (Winter rain)"     = seasonal_mean(reg_monthly, 6:8),
  "Apr-Sep (Winterrain)" = seasonal_mean(reg_monthly, 4:9)
)

# Standardize and print values for 1877/78
standardize <- function(s) {
  ref <- s$year %in% std_years
  for (r in names(masks)) s[[r]] <- (s[[r]] - mean(s[[r]][ref])) / sd(s[[r]][ref])
  s[s$year %in% std_years, ]
}
results <- do.call(rbind, lapply(names(seasons), function(sn) {
  z   <- standardize(seasons[[sn]])
  row <- z[z$year == 1878, ]
  do.call(rbind, lapply(names(masks), function(r) data.frame(
    season     = sn,
    region     = r,
    anomaly_SD = round(row[[r]], 2),
    rank_dry   = rank(z[[r]])[z$year == 1878],       # 1 = trockenste Saison
    n_years    = nrow(z)
  )))
}))
print(results, row.names = FALSE)
write.csv(results, "niederschlag_1877_78_regionen.csv", row.names = FALSE)