# Regression tests for the RA 0/360 seam in propaneGenWCS().
#
# propaneGenWCS() used raw min/max/midpoints of scanned RA values, which is
# wrong for any footprint straddling the seam: a WAVES-wide RMS subset near
# RA 0 gave CRVAL1 = (0.43 + 359.57)/2 = 180 (TAN undefined there for these
# frames) and NAXIS from diff(range()) with min > max, i.e. -Inf pixels.
#
# The seam fixture is built IN MEMORY from the bundled stack frames by
# shifting CRVAL1 so the field straddles RA = 0, then scanning via image_list.
# No files are written and there is no foreach/dopar anywhere in this file
# (a torn-down cluster backend kills later Rfits calls in the session; see
# the header of test-propaneStackWarpInVar.R). image_list is passed through
# to Rfits_key_scan, which with cores = NULL never registers a backend.
#
# The key property is longitude invariance: a rigid RA shift of the same
# field must give the same CRVAL2/pixscale/NAXIS/CRPIX, and CRVAL1 shifted by
# the same amount (mod 360). Before the fix the seam case errored inside
# wcss2p ('invalid for gnomonic projection') after emitting -Inf NAXIS.

.scan_frames = function(delta_RA = 0) {
  suppressMessages(library(Rfits))
  dir_stack = system.file('extdata/stack', package = 'ProPane')
  frames = sort(list.files(dir_stack, pattern = '^image_[0-9]+\\.fits$',
                           full.names = TRUE))
  image_list = lapply(frames, function(f) {
    im = suppressMessages(Rfits_read_image(f, ext = 2))
    im$keyvalues$CRVAL1 = (im$keyvalues$CRVAL1 + delta_RA) %% 360
    im
  })
  image_list
}

test_that("propaneGenWCS is longitude-invariant across the RA 0/360 seam", {
  skip_on_cran()
  suppressMessages(library(Rfits))
  suppressMessages(library(Rwcs))

  images_plain = .scan_frames(delta_RA = 0)
  # Shift so the ~0.18 deg field sits centred on RA = 0.
  delta = (360 - images_plain[[1]]$keyvalues$CRVAL1) %% 360
  images_seam = .scan_frames(delta_RA = delta)

  kv_plain = propaneGenWCS(image_list = images_plain)
  kv_seam = propaneGenWCS(image_list = images_seam)

  # CRVAL1 must follow the shift (circularly); everything else must not move.
  expect_equal((kv_plain$CRVAL1 + delta) %% 360, kv_seam$CRVAL1 %% 360,
               tolerance = 1e-8)
  for (key in c('CRVAL2', 'NAXIS1', 'NAXIS2', 'CRPIX1', 'CRPIX2',
                'CD1_1', 'CD1_2', 'CD2_1', 'CD2_2')) {
    expect_equal(kv_plain[[key]], kv_seam[[key]], tolerance = 1e-8,
                 info = key)
  }

  # The returned seam WCS must actually contain every input corner. Before
  # the fix the tangent point landed at RA ~ 180 and this projection threw.
  info = Rfits_key_scan(image_list = images_seam, get_corners = TRUE)
  df = as.data.frame(info)
  ra = unlist(df[, grep('corner_.*_RA', names(df))], use.names = FALSE)
  dec = unlist(df[, grep('corner_.*_Dec', names(df))], use.names = FALSE)
  xy = Rwcs_s2p(ra, dec, keyvalues = kv_seam)
  expect_true(all(is.finite(xy)))
  expect_true(all(xy[, 'x'] >= 0 & xy[, 'x'] <= kv_seam$NAXIS1 + 1))
  expect_true(all(xy[, 'y'] >= 0 & xy[, 'y'] <= kv_seam$NAXIS2 + 1))
})

test_that("propaneGenWCS refuses footprints too wide for TAN, informatively", {
  skip_on_cran()
  suppressMessages(library(Rfits))

  images_plain = .scan_frames(delta_RA = 0)
  # Two copies of the field on opposite sides of the sky: ~180 deg apart.
  images_far = .scan_frames(delta_RA = 180)
  expect_error(
    propaneGenWCS(image_list = c(images_plain[1:2], images_far[1:2])),
    'too wide for a single TAN'
  )
})