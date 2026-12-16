truth_params <- function() {
  band_params(
    band_voigtian("b1", x0 = 1070, sigma = 9, gamma = 4, amp = 25),
    band_voigtian("b2", x0 = 1130, sigma = 9, gamma = 4, amp = 22),
    band_gaussian("b3", x0 = 1180, sigma = 10, amp = 5)
  )
}
start_params <- function() {
  band_params(
    band_voigtian("b1", x0 = 1065, sigma = 10, gamma = 3, amp = 20),
    band_voigtian("b2", x0 = 1125, sigma = 10, gamma = 3, amp = 20),
    band_gaussian("b3", x0 = 1185, sigma = 8, amp = 4)
  )
}
sim_spec <- function(noise = 0.003, n = 1, seed = 1) {
  band_simulate(truth_params(), x = seq(1020, 1260, by = 2), noise = noise,
                n = n, seed = seed)
}
