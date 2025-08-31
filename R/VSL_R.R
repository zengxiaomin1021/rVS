#' VS-Lite model of tree ring width growth.
#' 
#' \code{VSLite} simulates tree ring width growth.
#' 
#' R port of VS-Lite Model of Tree Ring Width by Suz TOlwinski-Ward, 2015. For more references,
#' see xxxxyyyyyzzzz.
#' 
#' Inputs
#' @param syear Start year of simulation.
#' @param eyear End year of simulation.
#' @param phi Latitude of site (in degrees N).
#' @param T (12 x Nyrs) Matrix of ordered mean monthly temperatures (in degEes C).
#' @param P (12 x Nyrs) Matrix of ordered accumulated monthly precipitation (in mm).
#' @param substep Use leaky bucket code with sub-monthly time-stepping? (TRUE/FALSE) 
#' @param I_0 lower bound of integration window (months before January in NH)
#' @param I_f upper bound of integration window (months after January in NH)
#' @param hydroclim Switch; value is either "P" (default) or "M" depending on whether the 
#' second input climate variable is precipitation, in which case soil moisture is estimated
#' using the Leaky Bucket model of the CPC, or soil moisture, in which case the inputs are 
#' used directly to compute the growth response.
#' @param display show model descripition

#' 
#' Estimated parameters
#' @param T1 Lower temperature threshold for growth to begin (scalar, deg. C). p[1]
#' @param T2 Upper temperature threshold for growth sensitivity to temp (scalar, deg. C). p[2]
#' @param M1 Lower moisture threshold for growth to begin (scalar, v.v). p[3]
#' @param M2 Upper moisture threshold for growth sensitivity to moisture (scalar, v/v). p[4]
#' @param Mmax Scalar maximum soil moisture held by the soil (in v/v). p[5]
#' @param Mmin Scalar minimum soil moisture (for error-catching) (in v/v).  p[6]
#' @param alph Scalar runoff parameter 1 (in inverse months).  p[7]
#' @param m.th Scalar runoff parameter 3 (unitless).  p[8]
#' @param mu.th Scalar runoff parameter 2 (unitless).  p[9]
#' @param rootd Scalar root/"bucket" depth (in mm).  p[10]
#' @param M0 Initial value for previous month's soil moisture at t = 1 (in v/v). p[11]

#' 
#' @return trw
#' @return gT
#' @return gM
#' @return gE
#' @return M
#' @return potEv
#' @return sample.mean.width 
#' @return sample.std.width 
#' 
#' @seealso \code{\link{compute.gE}},\code{\link{std.ramp}},\code{\link{leakybucket.monthly}},\code{\link{leakybucket.submonthly}}
#'
#' @export
####################################################################################################


VSLite <- function(syear, eyear, phi, T, P, p, display = 0, substep = 0,
                   I_0 = 0, I_f = 12, hydroclim = "P"){
  
  #############################################################################
  if(display==1){
    print('--------------------------------------------------------------')
    print('Vaganov-Shashkin Lite Model of Tree Ring Width for R [VSL_R] [version 1.0]')
    print(' ')}
  
  #############################################################################
  nyrs <- length(syear:eyear)
  Gr <- gT <- gM <- M <- potEv <- matrix(NA,12,nyrs)
  #############################################################################
  
  ## Load in soil moisture, or estimate it with the Leaky Bucket model:
  if(hydroclim == "M"){
    ## Read in soil moisture:
    M = P
  }else{# Compute soil moisture:
    if(substep == 1){
      M <- leakybucket.submonthly(syear,eyear,phi,T,P,p)
    }else{
      M <- leakybucket.monthly(syear,eyear,phi,T,P,p)
    }
    if(substep !=1 && substep != 0){
      cat("'substep' param must either be set to 1 or 0.");
      return
    }
  }
  
  
  # Compute gE, the scaled monthly proxy for insolation:
  gE <- compute.gE(phi)
  
  #############################################################################
  ### Calculate Growth Response functions gT and gM
  
  # Temperature growth response:
  gT <- std.ramp(T,p[1],p[2])
  
  # Soil moisture growth response:
  gM <- std.ramp(M,p[3],p[4])
  
  # Compute overall growth rate:
  Gr <- kronecker(matrix(1,1,nyrs),gE)*pmin(gT,gM)
  
  ############## Compute proxy quantity from growth responses #################
  width <- matrix(NA,nyrs,1)
  if (phi > 0){ # Site in Northern Hemisphere:
    if (I_0 < 0){ # if we include part of the previous year in each year's modeled growth:
      startmo <- 13 + I_0
      endmo <- I_f
      # use average of growth data across modeled years to estimate first year's growth due
      # to previous year:
      width[1] <- sum(Gr[1:endmo,1]) + sum(rowMeans(Gr[startmo:12,]))
      for(cyear in 2:nyrs){
        width[cyear] <- colSums(Gr[startmo:12,cyear-1]) + colSums(Gr[1:endmo,cyear])
      }
    }else{ # no inclusion of last year's growth conditions in estimates of this year's growth:
      startmo <- I_0 + 1
      endmo <- I_f
      width <- colSums(Gr[startmo:endmo,])
    }
  }
  if(phi < 0){ # if site is in the Southern Hemisphere:
    # (Note: in the Southern Hemisphere, ring widths are dated to the year in which growth began!)
    startmo <- 7 + I_0 # (eg. I_0 = -4 in SH corresponds to starting integration in March of cyear)
    endmo <- I_f - 6 # (eg. I_f = 12 in SH corresponds to ending integraion in June of next year)
    for (cyear in 1:(nyrs-1)){
      width(cyear) <- sum(Gr[startmo:12,cyear]) + sum(Gr[1:endmo,cyear+1])
    }
    # use average of growth data across modeled years to estimate last year's growth due
    # to the next year:
    width[nyrs] <- sum(Gr[startmo:12,nyrs])+sum(rowMeans(Gr[1:endmo,]))
  }
  
  # Simulated proxy series standardized width:
  trw <- t((width-mean(width))/sd(width)) 
  
  #############################################################################
  # Return output:
  out <- list(trw = trw, Gr = Gr, gT = gT, gM = gM, gE = gE, M = M, potEv = potEv,
             sample.mean.width = mean(width), sample.std.width = sd(width))
  return(out)
  return(out)
  
}


