# Internal C wrappers

hamilton_filter_cpp <- function(log_lik, P) {
  .Call(`_fMarkovSwitching_hamilton_filter_c`, log_lik, P)
}

kim_smoother_cpp <- function(filt_prob, pred_prob, P) {
  .Call(`_fMarkovSwitching_kim_smoother_c`, filt_prob, pred_prob, P)
}

simulate_states_cpp <- function(nr, P, u) {
  .Call(`_fMarkovSwitching_simulate_states_c`, as.integer(nr), P, u)
}
