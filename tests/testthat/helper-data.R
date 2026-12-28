# Data of Lleonart et al. (2000), Appendix B (from Packard & Boardman 1988)
# with the published normalized values (Y*) and shape factors exp(e).

B1 <- data.frame(
  X = c(10.223, 11.184, 12.251, 11.922, 11.485, 11.625, 11.303, 11.662,
        11.415, 11.684, 11.668, 11.322, 12.553, 12.213, 10.814, 10.493),
  Y = c(1.184, 1.371, 1.676, 1.662, 1.509, 1.539, 1.481, 1.417,
        1.364, 1.508, 1.535, 1.387, 1.522, 1.502, 1.256, 1.230),
  Group = rep(c("g1", "g2"), each = 8),
  Ystar = c(1.4313, 1.4340, 1.5136, 1.5682, 1.5122, 1.5124, 1.5228, 1.3854,
            1.3804, 1.4699, 1.4995, 1.4223, 1.3216, 1.3633, 1.3868, 1.4257),
  expe  = c(0.9903, 0.9922, 1.0473, 1.0851, 1.0463, 1.0465, 1.0537, 0.9586,
            0.9551, 1.0171, 1.0376, 0.9841, 0.9145, 0.9433, 0.9596, 0.9865),
  stringsAsFactors = FALSE)

B2 <- data.frame(
  X = c(3.050, 2.783, 2.492, 3.543, 2.495, 4.088, 4.264, 3.200, 4.038, 3.855),
  Y = c(2.349, 2.129, 1.936, 2.813, 1.908, 3.307, 3.405, 2.528, 3.217, 3.102),
  Group = rep(c("g1", "g2"), each = 5),
  Ystar = c(2.6447, 2.6491, 2.7176, 2.6893, 2.6748, 2.7044, 2.6594, 2.7009, 2.6664, 2.7046),
  expe  = c(0.9865, 0.9881, 1.0136, 1.0031, 0.9977, 1.0087, 0.9919, 1.0074, 0.9946, 1.0088),
  stringsAsFactors = FALSE)

# Simulated data: three groups with a common allometric slope, two traits
sim_data <- function(n = 60, b = 0.8, seed = 1){
  set.seed(seed)
  g <- rep(c("A", "B", "C"), length.out = n)
  x <- runif(n, 1, 3) * c(A = 1, B = 1.3, C = 1.6)[g]
  ga <- c(A = 1, B = 1.15, C = 0.9)[g]
  data.frame(X = x, g = g,
             Y1 = ga * x^b * exp(rnorm(n, 0, 0.05)),
             Y2 = 2 * ga * x^1.3 * exp(rnorm(n, 0, 0.05)),
             stringsAsFactors = FALSE)
}

# independent OLS on log scale
ols_log <- function(x, y) unname(coef(lm(log(y) ~ log(x))))
