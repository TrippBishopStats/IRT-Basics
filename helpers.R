
llike <- function(theta, x, d, a) {
  p <- (1+exp(-a*(theta - d)))^(-1)
  sum(x*log(p) + (1-x)*log(1-p))
}

# the score function of the 1PL model. Must do chain rule carefully.
score <- function(theta, x, d, a) {
  p <- (1+exp(-a*(theta - d)))^(-1)
  sum(x*(1-p)/(a) - (1-x)*a*p*(1-p)/(1 - p))
}

person_estimate <- function(x, d, a=1, conf.level=0.95) {
  # find the value of theta that maximises the likelihood
  theta_h <- optim(0, llike, gr=score, control=list(fnscale=-1), hessian=TRUE, 
                   method="Brent", lower=-4, upper=4, x=x, d=d, a=a)
  
  # The information is the negative of the Hessian. Variance is inverse of info.
  se <- (1/sqrt(-1*theta_h$hessian)) |> drop()
  z <- qnorm(conf.level + (1 - conf.level)/2)
  
  lwr <- theta_h$par - z*se
  upr <- theta_h$par + z*se
  list(
    "est" = theta_h$par,
    "SEE" = se,
    "CI" = c("lower"=lwr, "upper"=upr)
  )
}

generate_person_responses <- (function(theta, d, a=1) {
  p <- (1+exp(-a*(theta - d)))^(-1)
  rbinom(n=length(d), size=1, p)
}) |> Vectorize(vectorize.args="theta")

IRF <- function(theta,d,a=1) {
  (1+exp(-a*(theta - d)))^(-1)
}

IIC <- function(theta,d,a=1) {
  p <- (1+exp(-a*(theta - d)))^(-1)
  a^2*p*(1-p)
}

TIC <- function(deltas) {
  theta <- seq(-3,3,0.1)
  tic <- apply(matrix(theta, ncol=1), MARGIN=1, FUN=IIC, d=deltas) |> 
    apply(MARGIN=2, sum)
  cbind(theta, tic)
}