propaneFrameFinder = function(filelist = NULL,
                            dirlist = NULL,
                            extlist = 1,
                            RAcen = 180,
                            Deccen = 0,
                            rad = 1,
                            cores = 1,
                            plot = TRUE,
                            proj = TRUE,
                            border = 'red',
                            col = hsv(alpha=0.2),
                            bg = par("bg"),
                            ...){

  FrameInfo = Rfits_key_scan(filelist = filelist,
                             dirlist = dirlist,
                             extlist = extlist,
                             cores = cores,
                             get_dim = TRUE,
                             get_centre = TRUE,
                             get_corners = TRUE,
                             get_pixscale = TRUE,
                             data.table = FALSE,
                             ...)

  MatchInfo_Cen = coordmatchsing(RAcen,
                           Deccen,
                           FrameInfo[,c('centre_RA','centre_Dec')], rad=rad + FrameInfo$pixscale*sqrt(FrameInfo$dim_1^2 + FrameInfo$dim_2^2)/2/3600, radunit='deg')


  GoodID = MatchInfo_Cen$ID

  GoodID = GoodID[!is.na(GoodID)]

  if(length(GoodID) == 0L){
    message('No files overlap with target region!')
    return(NULL)
  }else{
    GoodID = sort(unique(GoodID))

    Nmatch = length(GoodID)
  }

  FrameInfo = FrameInfo[GoodID,]

  longlim = RAcen + c(-rad,rad)/cos(Deccen*pi/180)
  latlim = Deccen + c(-rad,rad)

  if(plot == FALSE){
    return(invisible(FrameInfo))
  }

  if(proj){
    magproj(RAcen, Deccen,
            type = 'p',
            longlim = longlim,
            latlim = latlim,
            centre = c(RAcen, Deccen),
            labloc = c(longlim[2] + rad/cos(Deccen*pi/180)/20, latlim[1] -  rad/20),
            pch = 4, cex = 5,
            fliplong = TRUE
    )
    mtext('RA / deg', side = 1)
    mtext('Dec / deg', side = 2)

    for(i in 1:dim(FrameInfo)[1]){
      magproj(as.numeric(FrameInfo[i,c('corner_BL_RA','corner_TL_RA','corner_TR_RA','corner_BR_RA')]),
              as.numeric(FrameInfo[i,c('corner_BL_Dec','corner_TL_Dec','corner_TR_Dec','corner_BR_Dec')]),
              type = 'pl',
              border = border,
              col = col,
              add = TRUE
      )
    }
  }else{
    magplot(RAcen, Deccen,
            xlim = rev(longlim),
            ylim = latlim,
            asp = 1/cos(Deccen*pi/180),
            pch = 4, cex = 5,
            xlab = 'RA / deg',
            ylab = 'Dec / deg'
            )

    for(i in 1:dim(FrameInfo)[1]){
      polygon(as.numeric(FrameInfo[i,c('corner_BL_RA','corner_TL_RA','corner_TR_RA','corner_BR_RA')]),
              as.numeric(FrameInfo[i,c('corner_BL_Dec','corner_TL_Dec','corner_TR_Dec','corner_BR_Dec')]),
              border = border,
              col = col
              )
    }
  }
  legend('topleft', legend = paste('Nmatch:', Nmatch), bg=bg)

  return(invisible(FrameInfo))
}

propaneGenWCS = function(filelist = NULL, dirlist = NULL, image_list = NULL, rotation = 'North',
                         CRVAL1 = NULL, CRVAL2 = NULL, pixscale = NULL,
                         NAXIS1 = NULL, NAXIS2 = NULL, CRPIX1 = NULL, CRPIX2 = NULL,
                         CTYPE1 = "RA---TAN", CTYPE2 = "DEC--TAN",
                         CD1_1 = NULL, CD1_2 = NULL, CD2_1 = NULL, CD2_2 = NULL,
                         CUNIT1 = "deg", CUNIT2 = "deg", ...){

  info = Rfits_key_scan(filelist = filelist,
                        dirlist = dirlist,
                        image_list = image_list,
                        get_centre = TRUE,
                        get_rotation = TRUE,
                        get_corners = TRUE,
                        get_extremes = TRUE,
                        get_pixscale = TRUE,
                        ...)

  # RA is circular, so raw min/max/midpoints of scanned RA values are wrong for
  # any footprint that straddles the 0/360 seam: the WAVES-wide RMS tiles near
  # RA 0 gave CRVAL1 = (0.43 + 359.57)/2 = 180 (the opposite side of the sky,
  # where TAN projection is undefined) and NAXIS1 from diff(range(...)) with
  # min > max, i.e. a negative pixel count. The fix is to pick a reference
  # longitude and re-express every RA relative to it before doing linear
  # arithmetic. Unwrapping each value to within 180 deg of the reference is
  # exact for any footprint narrower than 180 deg in RA, and leaves non-seam
  # fields untouched to machine precision (adding then subtracting the same
  # reference cancels for values already near it).
  RA_ref = info$centre_RA[1]
  if(is.na(RA_ref)){RA_ref = 0}
  .unwrap = function(ra){(ra - RA_ref + 180) %% 360 - 180 + RA_ref}

  RA_u = .unwrap(c(info$min_RA, info$max_RA))
  RA_span = diff(range(RA_u, na.rm = TRUE))

  # A TAN (gnomonic) target cannot represent points 90 deg or more from its
  # tangent point, so refuse early and informatively rather than dying in
  # wcss2p with 'invalid for gnomonic projection' after building a header.
  if(is.finite(RA_span) && RA_span >= 180 && grepl('TAN', CTYPE1)){
    stop('Input frames span ', round(RA_span, 1), ' deg of RA: too wide for a single TAN projection. Subset the inputs to one contiguous region, or use an all-sky projection (e.g. CTYPE1 = "RA---CAR", CTYPE2 = "DEC--CAR") with manual CRVAL/NAXIS/CRPIX.')
  }

  manual = TRUE #don't do final adjustment if NAXIS and CRPIX input is fully manual
  if(is.null(CRVAL1)){
    CRVAL1 = ((min(RA_u, na.rm = TRUE) + max(RA_u, na.rm = TRUE))/2) %% 360
  }
  if(is.null(CRVAL2)){
    CRVAL2 = (min(info$min_Dec) + max(info$max_Dec))/2
  }
  if(is.null(pixscale)){
    pixscale = min(info$pixscale)
  }
  if(is.null(NAXIS1)){
    # RA_span is seam-safe (see above); the cos() factor stays worst-case.
    NAXIS1 = ceiling(3600*RA_span * cos(max(abs(info$min_Dec), abs(info$max_Dec))*pi/180)/pixscale)
    manual = FALSE
  }
  if(is.null(NAXIS2)){
    NAXIS2 = ceiling(3600*diff(range(info$min_Dec, info$max_Dec))/pixscale)
    manual = FALSE
  }
  if(is.null(CRPIX1)){
    CRPIX1 = NAXIS1/2 + 0.5
    manual = FALSE
  }
  if(is.null(CRPIX2)){
    CRPIX2 = NAXIS2/2 + 0.5
    manual = FALSE
  }
  if(is.null(CD1_1)){
    CD1_1 = -pixscale/3600
  }
  if(is.null(CD1_2)){
    CD1_2 = 0
  }
  if(is.null(CD2_1)){
    CD2_1 = 0
  }
  if(is.null(CD2_2)){
    CD2_2 = pixscale/3600
  }

  keyvalues = Rwcs_setkeyvalues(
    CRVAL1 = CRVAL1,
    CRVAL2 = CRVAL2,
    NAXIS1 = NAXIS1,
    NAXIS2 = NAXIS2,
    CRPIX1 = CRPIX1,
    CRPIX2 = CRPIX2,
    CTYPE1 = CTYPE1,
    CTYPE2 = CTYPE2,
    CUNIT1 = CUNIT1,
    CUNIT2 = CUNIT2,
    CD1_1 = CD1_1,
    CD1_2 = CD1_2,
    CD2_1 = CD2_1,
    CD2_2 = CD2_2
  )

  if(is.character(rotation)){
    rotation = tolower(rotation)
    if(rotation == 'north'){rotation = 0}
    if(rotation == 'east'){rotation = 90}
    if(rotation == 'south'){rotation = 180}
    if(rotation == 'west'){rotation = 270}

    if(rotation == 'get'){
      #The below is so the modular rotation arithmetic is more biased to align vertically.
      temp_rot = info$rotation_North
      temp_rot = temp_rot %% 90
      temp_rot[temp_rot > 45] = temp_rot[temp_rot > 45] - 90
      rotation = mean(temp_rot, na.rm=TRUE)
    }
  }

  if(rotation != 0){
    keyvalues = propaneWCSmod(keyvalues, delta_rot = -rotation)
  }

  if(manual == FALSE){
    #don't do final adjustment if NAXIS and CRPIX input is fully manual
    RAcorners = c(info$corner_BL_RA, info$corner_BR_RA, info$corner_TL_RA, info$corner_TR_RA)
    Deccorners = c(info$corner_BL_Dec, info$corner_BR_Dec, info$corner_TL_Dec, info$corner_TR_Dec)

    xycorners = Rwcs_s2p(RAcorners, Deccorners, keyvalues=keyvalues, ...)

    xlo = ceiling(min(xycorners[,'x'], na.rm=TRUE))
    xhi = ceiling(max(xycorners[,'x'], na.rm=TRUE))
    ylo = ceiling(min(xycorners[,'y'], na.rm=TRUE))
    yhi = ceiling(max(xycorners[,'y'], na.rm=TRUE))

    if(xlo != 1L){
      keyvalues$CRPIX1 = keyvalues$CRPIX1 - xlo + 1L
    }
    if(ylo != 1L){
      keyvalues$CRPIX2 = keyvalues$CRPIX2 - ylo + 1L
    }

    keyvalues$NAXIS1 = xhi - xlo + 1L
    keyvalues$NAXIS2 = yhi - ylo + 1L
  }

  return(keyvalues)
}
