# =============================================================================
# SOUTH AMERICAN ARID DIAGONAL (SAAD)
#
# Script 01 - Summary:
# Classifies South America according to the Köppen-Geiger climate
# classification using WorldClim 2.1 temperature and precipitation data,
# and extracts the dry-climate classes associated with the SAAD.
#
# Input data:
# WorldClim 2.1 rasters are expected in:
# inputs/WorldClim2.1_SouthAmerica/
#
# Author: Jorge Hurtado-Pidal
# =============================================================================

# -----------------------------------------------------------------------------
# 0. PREPARE ENVIRONMENT
# -----------------------------------------------------------------------------

cat("\014")
rm(list = ls())
graphics.off()

library(terra)


# -----------------------------------------------------------------------------
# 1. PATHS
# -----------------------------------------------------------------------------

input_dir  <- "inputs/WorldClim2.1_SouthAmerica"
output_dir <- "outputs/Koppen_SAAD"

tavg_file <- file.path(input_dir, "WC_tavg_SA.tif")
prec_file <- file.path(input_dir, "WC_prec_SA.tif")


# -----------------------------------------------------------------------------
# 2. LOAD RASTERS
# -----------------------------------------------------------------------------

tavg <- rast(tavg_file)
prec <- rast(prec_file)

climate <- c(tavg, prec)


# -----------------------------------------------------------------------------
# 3. KÖPPEN-GEIGER FUNCTION
# -----------------------------------------------------------------------------

koppen <- function(x) {
  
  if (is.null(dim(x))) x <- matrix(x, nrow = 1)
  
  out <- rep(NA_integer_, nrow(x))
  valid <- complete.cases(x)
  
  if (!any(valid)) return(out)
  
  x <- x[valid, , drop = FALSE]
  
  T <- x[, 1:12, drop = FALSE]
  P <- x[, 13:24, drop = FALSE]
  
  apr_sep <- 4:9
  oct_mar <- c(1:3, 10:12)
  
  T_aprsep <- rowMeans(T[, apr_sep, drop = FALSE])
  T_octmar <- rowMeans(T[, oct_mar, drop = FALSE])
  
  summer_aprsep <- T_aprsep > T_octmar
  
  P_aprsep <- rowSums(P[, apr_sep, drop = FALSE])
  P_octmar <- rowSums(P[, oct_mar, drop = FALSE])
  
  Ps <- ifelse(summer_aprsep, P_aprsep, P_octmar)
  Pw <- ifelse(summer_aprsep, P_octmar, P_aprsep)
  
  dry_aprsep <- apply(P[, apr_sep, drop = FALSE], 1, min)
  wet_aprsep <- apply(P[, apr_sep, drop = FALSE], 1, max)
  dry_octmar <- apply(P[, oct_mar, drop = FALSE], 1, min)
  wet_octmar <- apply(P[, oct_mar, drop = FALSE], 1, max)
  
  Psdry <- ifelse(summer_aprsep, dry_aprsep, dry_octmar)
  Pswet <- ifelse(summer_aprsep, wet_aprsep, wet_octmar)
  Pwdry <- ifelse(summer_aprsep, dry_octmar, dry_aprsep)
  Pwwet <- ifelse(summer_aprsep, wet_octmar, wet_aprsep)
  
  MAT <- rowMeans(T)
  MAP <- rowSums(P)
  Pdry <- apply(P, 1, min)
  Thot <- apply(T, 1, max)
  Tcold <- apply(T, 1, min)
  Tmon10 <- rowSums(T > 10)
  
  Pthreshold <- 2 * MAT + 14
  Pthreshold[Pw > Ps * 2.333] <- 2 * MAT[Pw > Ps * 2.333]
  Pthreshold[Ps > Pw * 2.333] <- 2 * MAT[Ps > Pw * 2.333] + 28
  
  B <- MAP < 10 * Pthreshold
  BW <- B & MAP < 5 * Pthreshold
  BWh <- BW & MAT >= 18
  BWk <- BW & MAT < 18
  BS <- B & MAP >= 5 * Pthreshold
  BSh <- BS & MAT >= 18
  BSk <- BS & MAT < 18
  
  A <- Tcold >= 18 & !B
  Af <- A & Pdry >= 60
  Am <- A & !Af & Pdry >= 100 - MAP / 25
  Aw <- A & !Af & Pdry < 100 - MAP / 25
  
  C <- Thot > 10 & Tcold > 0 & Tcold < 18 & !B
  Cs <- C & Psdry < 40 & Psdry < Pwwet / 3
  Cw <- C & Pwdry < Pswet / 10
  
  overlap <- Cs & Cw
  Cs[overlap & Ps > Pw] <- FALSE
  Cw[overlap & Ps <= Pw] <- FALSE
  
  Csa <- Cs & Thot >= 22
  Csb <- Cs & !Csa & Tmon10 >= 4
  Csc <- Cs & !Csa & !Csb & Tmon10 >= 1
  
  Cwa <- Cw & Thot >= 22
  Cwb <- Cw & !Cwa & Tmon10 >= 4
  Cwc <- Cw & !Cwa & !Cwb & Tmon10 >= 1
  
  Cf <- C & !Cs & !Cw
  Cfa <- Cf & Thot >= 22
  Cfb <- Cf & !Cfa & Tmon10 >= 4
  Cfc <- Cf & !Cfa & !Cfb & Tmon10 >= 1
  
  D <- Thot > 10 & Tcold <= 0 & !B
  Ds <- D & Psdry < 40 & Psdry < Pwwet / 3
  Dw <- D & Pwdry < Pswet / 10
  
  overlap <- Ds & Dw
  Ds[overlap & Ps > Pw] <- FALSE
  Dw[overlap & Ps <= Pw] <- FALSE
  
  Dsa <- Ds & Thot >= 22
  Dsb <- Ds & !Dsa & Tmon10 >= 4
  Dsd <- Ds & !Dsa & !Dsb & Tcold < -38
  Dsc <- Ds & !Dsa & !Dsb & !Dsd
  
  Dwa <- Dw & Thot >= 22
  Dwb <- Dw & !Dwa & Tmon10 >= 4
  Dwd <- Dw & !Dwa & !Dwb & Tcold < -38
  Dwc <- Dw & !Dwa & !Dwb & !Dwd
  
  Df <- D & !Ds & !Dw
  Dfa <- Df & Thot >= 22
  Dfb <- Df & !Dfa & Tmon10 >= 4
  Dfd <- Df & !Dfa & !Dfb & Tcold < -38
  Dfc <- Df & !Dfa & !Dfb & !Dfd
  
  E <- Thot <= 10 & !B
  ET <- E & Thot > 0
  EF <- E & Thot <= 0
  
  clase <- rep(NA_integer_, nrow(x))
  
  clase[Af]  <- 1
  clase[Am]  <- 2
  clase[Aw]  <- 3
  clase[BWh] <- 4
  clase[BWk] <- 5
  clase[BSh] <- 6
  clase[BSk] <- 7
  clase[Csa] <- 8
  clase[Csb] <- 9
  clase[Csc] <- 10
  clase[Cwa] <- 11
  clase[Cwb] <- 12
  clase[Cwc] <- 13
  clase[Cfa] <- 14
  clase[Cfb] <- 15
  clase[Cfc] <- 16
  clase[Dsa] <- 17
  clase[Dsb] <- 18
  clase[Dsc] <- 19
  clase[Dsd] <- 20
  clase[Dwa] <- 21
  clase[Dwb] <- 22
  clase[Dwc] <- 23
  clase[Dwd] <- 24
  clase[Dfa] <- 25
  clase[Dfb] <- 26
  clase[Dfc] <- 27
  clase[Dfd] <- 28
  clase[ET]  <- 29
  clase[EF]  <- 30
  
  out[valid] <- clase
  return(out)
}


# -----------------------------------------------------------------------------
# 4. GENERATE KÖPPEN-GEIGER CLASSIFICATION FOR SOUTH AMERICA
# -----------------------------------------------------------------------------

koppen_SA <- app(climate, koppen)
names(koppen_SA) <- "koppen_SA"


# -----------------------------------------------------------------------------
# 5. EXTRACT DRY-CLIMATE CLASSES
# -----------------------------------------------------------------------------

koppen_SAAD <- ifel(koppen_SA >= 4 & koppen_SA <= 7, koppen_SA, NA)
names(koppen_SAAD) <- "koppen_SAAD"


# -----------------------------------------------------------------------------
# 6. PLOT
# -----------------------------------------------------------------------------

plot(koppen_SA)
plot(koppen_SAAD)


# -----------------------------------------------------------------------------
# 7. SAVE
# -----------------------------------------------------------------------------

writeRaster(
  koppen_SA,
  file.path(output_dir, "koppen_SA.tif"),
  overwrite = TRUE,
  gdal = c("COMPRESS=LZW", "TILED=YES")
)

writeRaster(
  koppen_SAAD,
  file.path(output_dir, "koppen_SAAD.tif"),
  overwrite = TRUE,
  gdal = c("COMPRESS=LZW", "TILED=YES")
)
