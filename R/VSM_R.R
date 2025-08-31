#' VSM Vaganov-Shashkin Cambial Growth Model
# developed by Xiaomin Zeng, 2023/02/01.
#'
#' \code{VSM} simulates tree ring width growth.
#'
#' R port of VS Model of Tree Ring Width by Anchukaitis et al. (2020)
#' Reference: Anchukaitis, K.J., Evans, M.N., Hughes, M.K. and Vaganov, E.A.,
#' 2020. An interpreted language implementation of the Vaganov–Shashkin
#' tree-ring proxy system model. Dendrochronologia, 60: 125677..
#'
#' Inputs:
#' @param syear first years of T and P data.
#' @param eyear last year of T and P data.
#' @param phi Latitude of site (in degrees N).
#' @param T (366 x number of years) matrix of daily temperatures (oC).
#' @param P (366 x number of years) matrix of daily precipitation (mm).
#' @param p model parameters


#'
#' Outputs:
#' @return trw: simulated tree-ring width by cell number
#' @return trws: simulated tree-ring width by cell 'size'
#' @return nxylem: number of cells in the xylem
#' @return nCambium: number of cells in the cambium
#' @return Gr: daily growth rate
#' @return GrT: daily growth rate due to temperature
#' @return GrW: daily growth rate due to precipitation
#' @return GrE: daily growth rate duo to insolation
#' @return trans: transpiration
#' @return sm: soil moisture (v/v)
#' @return snow: snow depth
#' @return xmelt: snowmelt
#' @return dep: soil depth
#' @return fday:  the first day to begin growth
#' @return sday: start of growth as time of first differentiation
#' @return eday: end of growth as time of last differentiation


#'
#' @seealso \code{\link{compute.gE}},\code{\link{std.ramp}}
#'
#' @export
####################################################################################################

VSM_R <- function(T,P,phi,syear,eyear,p){

  #############################################################################
  if(p[1]==1){
    print('--------------------------------------------------------------')
    print('Vaganov-Shashkin Cambial Growth Model  for R [VSM_R] [version 1.0]')
    print(' ')}

  #############################################################################
  ### preallocation of working and output matrices for improved speed
  nyrs <- length(syear:eyear)
  Gr <- GrT <- GrW <- sm <- snow <- dep <- matrix(NA,366,nyrs)  # daily growth/environment variables
  SI <- RT <- AT <- KP <- DIV <- matrix(NA,200,nyrs)  # cell array variables

  #############################################################################
  ### parse operating variables from parameter and climate data
  # [parameter renaming isn't really necessary but is done to follow the original FORTRAN]
  Vm <- p[39] # fixed growth rate in S, G2, and M phases of mitosis
  Vs <- p[32]  # minimum critical growth, parameterized, otherwise dormancy
  SIG1 <- p[40] # maximum size of cell in G1 phase
  SIM <- p[43] # maximum cell size before mitosis occurs
  tc  <- p[44] # this is the time step in the cambial model  ...
  tn0  <- 1/tc  # ... which determines the cambial model iterations per model day


  # set the initial soil depth to the rooting depth from the parameters
  dep[1,1] <- p[14]


  #############################################################################
  ## SOLAR RADIATION
  # calculate two insolation vectors, one for normal and one for leap year
  # call the vectors as needed within the year loop depending on value of ydays
  # preallocate for speed and use the original FORTRAN formuclation
  latr <- (pi/180) * phi  # change to radians
  ndl <- dtsi <- hdl <- y <- sdd <- matrix(NA,366,2)
  lt <- matrix(NA,2,1)
  wcolumn <- 0

  for(tt in 365:366){
    wcolumn <- wcolumn + 1
    lt[wcolumn] <- length(1:tt)
    sdd[1:tt,wcolumn] <- t(asin(sin(pi*23.5/180)*sin(pi*(((1:tt) - 80)/180))))
    y[1:tt,wcolumn] <- -tan(matrix(1,tt,1)*c(latr))*tan(sdd[1:tt,wcolumn])
    y[y[,wcolumn] >= 1,wcolumn]  <- 1
    y[y[,wcolumn] <= -1,wcolumn] <- -1
    hdl[1:tt,wcolumn]  <- acos(y[1:tt,wcolumn])
    dtsi[1:tt,wcolumn] <- (hdl[1:tt,wcolumn] * sin(matrix(1,lt[wcolumn],1)*c(latr))*sin(sdd[1:tt,wcolumn])) + (cos(matrix(1,lt[wcolumn],1)*c(latr))*cos(sdd[1:tt,wcolumn])*sin(hdl[1:tt,wcolumn]))
    ndl[1:tt,wcolumn] <- dtsi[1:tt,wcolumn]/max(dtsi[1:tt,wcolumn]) # normalized day length, a 366 x 2 matrix; first column is for normal years; second column is for leap years
  }

  #############################################################################
  ### GROWTH MODELING MODULE


  ## -- YEAR CYCLE -- ##
  # iyear = is the calendar year the model is currently working on (e.g. 1977, 1978, 1979 ...)
  # cyear = is the integer number of simulation year (e.g. 1st, 2nd, 3rd ...)

  iyear <- c(syear:eyear)      # begin cycling over years
  ncambium <- nring <- ndays <- nxylem <- matrix(NA,length(iyear),1)
  fday <- stday <- sday <- eday <- matrix(NA,length(iyear),1)
  Vmin <- Vo <- V <- matrix(NA,1,1)
  stm <- GrTrans <- xmelt <- trans <- cellCount <- matrix(NA,366,length(iyear))



  for(cyear in 1:length(iyear)){
    # begin cycling over years
    #if(parameters$display == 1){cat("Modeling ", iyear[cyear], " ... ", "\n")}
    if(leap(iyear[cyear])){ndays[cyear] <- 366}else{
      ndays[cyear] <- 365}

    ## INITIALIZE CAMBIUM
    # set the initial state of the cambium and a few other things if this the first simulation year
    if(iyear[cyear] == syear || p[31] == 0){  # if this is the first year of the simulation, create a generic cambium
      ncambium[cyear] <- 1  # Create a single cambial cell ...
      SI[1,cyear] <- SIM/2  # ... start it at half the size it needs to achieve mitosis
      DIV[1,cyear] <- 1     # .... make it capable of division
      nring[cyear] <- ncambium[cyear]   # number of cells in the file, calculated as nring = all tracheids + all cambial cells
      RT[1,cyear] <- 0      # initialize the characteristics of that first cambial cell for the first year
      AT[1,cyear] <- 0      # initialize the characteristics of that first cambial cell for the first year
      KP[1,cyear] <- 0      # initialize the characteristics of that first cambial cell for the first year
      sm[1,1] <- p[11]          # initialize soil moisture from the parameter file for the first day of the simulation
      snow[1,1] <- p[10]    # initialize snow depth from the parameter file for the first day of the simulation
      ndiv <- 0}else{  # otherwise, this information is taken from end of previous growth season's cambium
        ncambium[cyear] <- ncambium[cyear-1]  # new cambium is the cambium from the end of the previous year
        nring[cyear] <- ncambium[cyear]      # the number of total cells is equal to the number of cambials cells, to start
        SI[1:ncambium[cyear],cyear] <- SI[1:ncambium[cyear],cyear - 1]
        DIV[1:ncambium[cyear],cyear] <- DIV[1:ncambium[cyear],cyear - 1]
        RT[1:ncambium[cyear],cyear] <- 0
        KP[1:ncambium[cyear],cyear] <- 0
        AT[1:ncambium[cyear],cyear] <- 0
        ndiv <- 0   # reset the number of divisions that have occurred
      }

    ## INITIATE GROWTH
    # calculate growing degree days; When it time to start growth?
    sum_temperature <- -Inf  # (re)initialize sum-of-temperature variable
    ttt <- 1                 # begin on the first day of the year (day counter)

    while(sum_temperature < p[23] && ttt < ndays[cyear]){  # as long as sum-of-temperatures has not crossed threshold to begin growth ...
      sum_temperature <- sum(T[ttt:(ttt + p[29]),cyear])   # used sum (for Octave) over the period set in the parameter K(9)
      fday[cyear] <- ttt + p[29]        # set the first day to begin growth to the current day (in case we cross the threshold)
      ttt <- ttt + 1                 # increment the day counter
    }

    ## SOIL THAWING
    # calculate growing degree days; When is it time to start soil thaw?
    sum_st_temperature <- -Inf  # (re)initialize sum-of-temperature variable
    st <- 1

    while(sum_st_temperature < p[20] && st < ndays[cyear]-p[30]){  # as long as sum-of-temperatures has not crossed threshold to begin thaw ...
      sum_st_temperature <- sum(T[st:(st+p[30]),cyear])    # ... sum (for Octave), over the period set in the parameter K(10)
      stday[cyear] <- st + p[30]
      st <- st + 1
      if(st == ndays[cyear] - (p[30] + 1)){stday[cyear] <- ndays[cyear]}  # this is the condition where soil thaw never begins (uncommon at best)
    }

    # calculate soil thaw and rooting depth for every day of the year, which modifies soil moisture availability and other parameters
    if(p[26] == 0){  # if soil thaw is turned 'off' ...
      # rooting depth is just a constant based on the parameters
      dep[1:ndays[cyear],cyear] <- p[14]}else{
        dep[1:stday[cyear],cyear] <- 0  # the original defaults to refreezing the soil at the beginning of each year

        for(i in (stday[cyear] + 1):ndays[cyear]){
          dep[i,cyear] = dep[i-1,cyear] + p[21] * T[i-1,cyear] * exp(-p[22] * dep[i-1,cyear])
          if(dep[i,cyear] < 0){
            dep[i,cyear] <- 0 # error catching, has to be a minimum root depth, of course
          }
          if(is.na(dep[i,cyear])){ # error catching
            dep[i,cyear] <- dep[i-1,cyear]
            if(is.na(dep[i,cyear])){  # error catching
              dep[i,cyear] = p[14]     # if T(i,cyear) is missing
            }
          }
        }
      }


    ## -- day cycle -- ##
    for(t in 1:ndays[cyear]){  # begin cycling over days in a year, starting with the first day (fday) calculated above
      tn <- tn0  # number of times the cambium simulation will run per day

      ## CALCULATE EXTERNAL GROWTH RATES, GrT(t) and GrW(t) based on the piece-wise linear growth function
      # We'll do this twice, once for 'T'emperature, once for soil moisture ('W'ater)

      # First, temperature
      x <- T[t,cyear]
      if (x < p[2]){
        GrT[t,cyear] <- 0
      } else if (x >= p[2] && x <= p[3]){
        GrT[t,cyear] <- (x - p[2])/(p[3] - p[2])
      } else if (x >= p[3] && x <= p[4]){
        GrT[t,cyear] <- 1
      } else if (x >= p[4] && x <= p[5]){
        GrT[t,cyear] <- (p[5] - x)/(p[5] - p[4])
      } else{
        GrT[t,cyear] <- 0
      }


      # Next, Soil moisture
      x <- sm[t,cyear]
      if (x < p[6]){
        GrW[t,cyear] <- 0
      } else if (x >= p[6] && x <= p[7]){
        GrW[t,cyear] = (x - p[6])/(p[7] - p[6])
      } else if (x >= p[7] && x <= p[8]){
        GrW[t,cyear] <- 1
      } else if (x >= p[8] && x <= p[9]){
        GrW[t,cyear] <- (p[9] - x)/(p[9] - p[8])
      } else{
        GrW[t,cyear] <- 0
      }


      # Are we in a leap year?
      # if parinput == 0 % ... if we are using normalized daylength ...
      if(ndays[cyear] == 366){
        GrE <- ndl[,2]
      } else {
        GrE <- ndl[,1]
      }


      # modifier for growth rate based on depth, but only if the thaw depth is less than the root depth
      if(dep[t,cyear] < p[14]){
        stm[t,cyear] <- dep[t,cyear]/p[14]
      } else {
        stm[t,cyear] <- 1
      }


      ## CAMBIAL MODEL

      # daily growth rate calculation
      Gr[t,cyear] <- GrE[t] * min(GrT[t,cyear],GrW[t,cyear]*stm[t,cyear])

      # start growth?
      # [t cyear Gr(t,cyear) GrE(t) GrW(t,cyear) GrT(t,cyear)]
      if(t >= fday[cyear]){  # only enter the growth and cambial blocks if it's time to start growth, otherwise, skip to end of the day cycle
        #############################################################################
        #### -- cambial (c) cycle -- ####
        for(c in 1:tn){
          j <- 1  #  begin with the first cell in the file, working from the cambial initial outward

          #############################################################################
          #### -- j cycle -- ####

          while(j <= nring[cyear]){  # while there are still cells in the file to be operated on ...
            Vmin[j] <- p[38] * (exp((p[37] + j*p[34])*0.4) - 5)  # minimum growth rate for position in the cell file
            Vo[j] <- (p[35] * j * p[34]) + p[36]    # position specific modifier for Gr(t)
            V[j] <- Vo[j] * Gr[t,cyear] * p[33]  # position specific growth rate

            # Proceed through the j-cycle decision tree
            if(DIV[j,cyear] != 0) {  # if the cell hasn't differentiated yet ...
              if(SI[j,cyear] <= SIG1) {  # and, if the cell in position j is not yet large enough to divide ...
                if(V[j] < Vs) {  # check if the cell enters dormancy
                  j <- j + 1
                } else {
                  if(V[j] < Vmin[j]) {  # check if the cell is growing too slowly, if it is ...
                    DIV[j,cyear] <- 0   # the cell can no longer divide
                    RT[j,cyear]  <- t + (c*tc)    # the time it exited the cambium (differentiated) is recorded
                    j <- j + 1
                  } else {   # if the cell is growing fast enough ...
                    SI[j,cyear] <- SI[j,cyear] + (V[j]*tc) # increment cell size as a function of growth rate
                    AT[j,cyear] <- AT[j,cyear] + tc        # increment time in cambium by cambium time step (fraction of a day)
                    j <- j + 1
                  }
                }
              } else {  # if the size of the cell is larger than the maximum for phase G1, start mitotic cycle (S, G2, and M phases)

                AT[j,cyear] <- AT[j,cyear] + tc     # increment the time spent in the cambium
                SI[j,cyear] <- SI[j,cyear] + (Vm*tc)     # while in the mitotic cycle (~S,G2) grow at constant rate

                if(SI[j,cyear] <= SIM) {  # is the cell big enough to divide yet?
                  j <- j + 1   # if not, go to the next cell in the file and work on it
                } else {  # if it is, its time to divide
                  ndiv <- ndiv + 1     # log this division
                  nring[cyear] <- nring[cyear] + 1    # Cell Divides! now, increase the number of cells in the ring by one ...
                  SI[(j+2):dim(SI)[1],cyear]  = SI[(j+1):(dim(SI)[1] - 1),cyear]  # ... and move everything in the file to account for the 'new' cell
                  AT[(j+2):dim(AT)[1],cyear]  = AT[(j+1):(dim(AT)[1] - 1),cyear]  # daughter cells are rows above mother cell
                  RT[(j+2):dim(RT)[1],cyear]  = RT[(j+1):(dim(RT)[1] - 1),cyear]
                  KP[(j+2):dim(KP)[1],cyear]  = KP[(j+1):(dim(KP)[1] - 1),cyear]
                  DIV[(j+2):dim(DIV)[1],cyear] = DIV[(j+1):(dim(DIV)[1] - 1),cyear]

                  # the 'new' cell, in position j
                  RT[j,cyear] <- 0                        # new cell hasn't yet differentiated ...
                  SI[j,cyear] <- SI[j,cyear]/2             # new cell is half the size of the mother cell ...
                  KP[j,cyear] <- KP[j,cyear] + 1           # increment the number of times the cell has divided by one
                  DIV[j,cyear] <- DIV[j,cyear]             # new cell is capable of division
                  AT[j,cyear] <- AT[j,cyear]
                  # the new cell, in position j+1
                  j <- j + 1
                  SI[j,cyear] <- SI[j - 1,cyear]           # new cell is half the size of the mother cell ...
                  AT[j,cyear] <- AT[j - 1,cyear]
                  RT[j,cyear] <- RT[j - 1,cyear]
                  KP[j,cyear] <- KP[j - 1,cyear]
                  DIV[j,cyear] <- 1                        # new cell is capable of division
                  j <- j + 1
                }
              }

            } else {
              j <- j + 1  # if the cell in position j is not capable of division, onto the next cell
            }


          }  # end j cycle

          # Before the beginning of the next cambial (c) cycle, account for state of the cellular file in a multidimensional array
          # not currently operational for speed purposes, since not yet used elsewhere
          # ccells(t,c,cyear) = nring(cyear);                            % number of total cells
          # ccambium(t,c,cyear) = sum(~isnan(DIV(:,cyear)));             % number of those cells which can divide (e.g. are still in the cambium)
          # cxylem(t,c,cyear) = ccells(t,c,cyear) - ccambium(t,c,cyear); % number of differentiated cells

        } # end c-cyle



      }  # end of day (t-cycle) here; soil moisture, transpiration, snow melt, soil thaw


      ## CALCULATE ENVIRONMENTAL VARIABLES
      # Calculate growth rate to use for the transpiration calculation (modified by rooting depth)


      if(t < fday[cyear]){
        GrTrans[t,cyear] <- 0 # no transpiration if no growth
      } else {
        GrTrans[t,cyear] <- Gr[t,cyear]
      }

      # transpiration
      trt <- p[18] * exp(T[t,cyear] * p[19])
      trans[t,cyear] <- trt * GrTrans[t,cyear]


      ## calculate snow melting and modified precipitation
      # First, did it snow or rain? How much? Is there still snow, and did it melt?


      if(p[27] == 0){
        snow[t,cyear] <- 0
        prsnow <- 0
        xmelt[t,cyear] <- 0
        prrain <- P[t,cyear]} else if (T[t,cyear] <= p[25]){  # if it's cold enough to snow ...
          prsnow <- P[t,cyear]  # Precipitation is in the form of snow ...
          prrain <- 0    # ... not rain ...
          xmelt[t,cyear] <- 0  # and there is no snow melt
        } else {  # if it's not cold enough to snow ...
          prrain <- P[t,cyear]    # Precipitation is in the form of rain ...
          prsnow <- 0             # ... not snow ...
          xmelt[t,cyear] <- p[24] * (T[t,cyear] - p[25])   # snow melts, if there is any.
          if(is.na(xmelt[t,cyear])){xmelt[t,cyear] <- 0}
          if((snow[t,cyear] - xmelt[t,cyear]) < 0){xmelt[t,cyear] <- snow[t,cyear]}  # you can't melt more snow than there is ...
          if(xmelt[t,cyear] < 0){xmelt[t,cyear] <- 0}
        }


      # Next, we'll figure out how much snow there will be for the next day
      if(t < ndays[cyear]){
        snow[t+1,cyear] <- snow[t,cyear] - xmelt[t,cyear] + prsnow    # snow for the next day is a function of melt and new snowfall
        if(snow[t+1,cyear] < 0){snow[t+1,cyear] <- 0}  # make sure we don't have negative snow depths
      } else if (t == ndays[cyear] && iyear[cyear] != eyear){
        snow[1,cyear+1] <- snow[t,cyear] - xmelt[t,cyear] + prsnow   # snow for the next day is a function of melt and new snowfall
        if(snow[1,cyear+1] < 0){snow[1,cyear+1] <- 0}  # make sure we don't have negative snow depths
      }


      # calculate soil moisture for the next day
      K6 <- min(p[17] * prrain,p[16])    # soil moisture recharge cannot exceed maximum daily infiltration
      xm <- min(xmelt[t,cyear],p[16])   # soil moisture recharge from snow melt cannot exceed maximum daily infiltration
      w <- sm[t,cyear] * dep[t,cyear] * (1 - p[15]) + K6 - trans[t,cyear] + xm    # available water used for soil moisture calculation
      if(is.na(w)){w <- 0}    # error catching
      if(w <= 0){w <- 0}      # available snow can't be less than zero


      if(t < ndays[cyear]){
        if(dep[t+1,cyear] > 0){ # ... as long as soil isn't completely frozen ... '
          sm[t+1,cyear] <- w/dep[t+1,cyear]
          if(sm[t+1,cyear] <= p[13]){sm[t+1,cyear] <- p[13]}  # error catching
          if(sm[t+1,cyear] >= p[12]){sm[t+1,cyear] <- p[12]}  # error catching
          if(is.na(sm[t+1,cyear])){sm[t+1,cyear] <- p[13]} # error catching

        } else {sm[t+1,cyear] <- sm[t,cyear]}   # for frozen soil
      } else if (t == ndays[cyear] && iyear[cyear] != eyear){  # check for soil moisture above Wmax or below Wmin
        if(dep[t,cyear] > 0){
          sm[1,cyear+1] <- w/dep[t,cyear]
        } else {sm[1,cyear+1] <- p[13]}

        if(sm[1,cyear+1] <= p[13]){sm[1,cyear+1] <- p[13]} # error catching
        if(sm[1,cyear+1] >= p[12]){sm[1,cyear+1] <- p[12]} # error catching
        if(is.na(sm[1,cyear+1])){sm[1,cyear+1 <- p[13]]} # error catching

      }



      cellCount[t,cyear] <- nring[cyear]


    }





    ## cambial state
    # Accounting for the state of the cambium and other annually resolved variables
    #i <- which(!is.na(DIV[,cyear]))
    ncambium[cyear] <- sum(DIV[,cyear],na.rm = TRUE)    # number of cells in the cambium for the start of the next year

    ii <- intersect(which(RT[,cyear] > 0), which(!is.na(RT[,cyear])))  # look for non-NaN and non-zero values within RT


    if(length(ii) != 0){
      sday[cyear] <- RT[ii[length(ii)],cyear]   # record start of growth (sday) as time of first differentiation
      eday[cyear] <- RT[ii[1],cyear]       # record end of growth (eday) as time of last differentiation
    } else {
      sday[cyear] <- NA
      eday[cyear] <- NA
    }


    # number of xlyem (non cambium) cells
    nxylem[cyear] <- nring[cyear] - ncambium[cyear]   # number of tracheid cells in the ring for the year

  } # end YEAR CYCLE




  ## FINAL ACCOUNTING AND OUTPUTS

  # Create two kinds of normalized ring width chronology using number of rings
  trw <- nxylem/mean(nxylem)          # calculate tree-ring width by cell number (good approximation)
  trws <- colSums(SI,na.rm = TRUE)/mean(colSums(SI,na.rm = TRUE))      # calculate tree-ring width by cell 'size' (ring width as an of integration of Gr as filtered through the cambial model)


  #############################################################################
  # Return output:
  out <- list(trw = trw, trws = trws, Gr = Gr, GrT = GrT, GrW = GrW, GrE = GrE,
             trans = trans, sm = sm, snow = snow, xmelt = xmelt, dep = dep,
              fday = fday, ncambium = ncambium, sday = sday, eday = eday)
  # return(trw)


}

