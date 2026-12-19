# Meat of the stacked rows with an internal simple random audit of fixed
# size, written without the package's helpers. `G` holds the rows of every
# unit, `G0` the rows the same units would have without the audit, and
# `idx` the audited units; v_i = G[i, ] - G0[i, ] is what the audit adds to
# unit i. Drawing m of n units without replacement has the second-phase
# variance m (1 - m/n) S_v^2, which is the unit-level sum of outer products
# less (1 - m/n) m vbar vbar'.
.ref_two_phase_meat <- function(G, G0, idx) {
  v <- G[idx, , drop = FALSE] - G0[idx, , drop = FALSE]
  m <- length(idx)
  crossprod(G) - (1 - m / nrow(G)) * m * tcrossprod(colMeans(v))
}
