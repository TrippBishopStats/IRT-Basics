library(ggplot2); library(latex2exp)
x <- c(1,1,0,0,0)
a <- 1
deltas <- c(-1.9,-0.6,-0.25,0.3,0.45)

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

theta = seq(-3,3,0.1)
tic <- apply(matrix(theta, ncol=1), MARGIN=1, FUN=IIC, d=deltas) |> 
  apply(MARGIN=2, sum)

TIC(deltas) |> ggplot() + geom_line(aes(x=theta, y=tic))

data.frame(
  x = seq(-3,3,0.1),
  y1 = IIC(thetas, deltas[2], a=1),
  y2 = IRF(thetas, deltas[2], a=1)
) |> ggplot(aes(x)) +
  geom_line(aes(y=y1), linetype="dashed", linewidth=1, colour="steelblue") +
  geom_line(aes(y=y2), linewidth=1, colour="magenta") +
  geom_segment(aes(x=deltas[2], y=0.5, yend=0), linetype="dotdash") +
  geom_segment(aes(x=deltas[2], y=0.5, xend=-3), linetype="dotdash") +
  annotate("text", label=TeX("$\\delta=-0.8378$"), y=0.52, x=-2) +
  labs(
    y=TeX("$p(x_{ij}=1|\\theta_i,\\alpha,\\delta_j)$"),
    x=TeX("\\theta")
  ) +
  theme_minimal()

debug(person_estimate)
person_estimate(x, deltas)
undebug(person_estimate)

x <- rep(x, times=5)
deltas <- rep(deltas, times=5)
person_estimate(x, deltas)

deltas <- c(-1.9,-0.6,-0.25,0.3,0.45)
deltas <- rep(deltas, times=10)
set.seed(23)
person_thetas <- rnorm(10) |> round(2)

generate_person_responses <- (function(theta, d, a=1) {
  p <- (1+exp(-a*(theta - d)))^(-1)
  rbinom(n=length(d), size=1, p)
}) |> Vectorize(vectorize.args="theta")

item_responses <- generate_person_responses(person_thetas, deltas)
  
apply(item_responses, MARGIN=2, sum)
estimated_thetas <- apply(item_responses, MARGIN=2, FUN=person_estimate, d=deltas, a=1) |> unlist() |> matrix(ncol=4, byrow=TRUE)

# how many of the true values are in the 95% CI? 
ifelse(person_thetas > estimated_thetas[,3] & person_thetas < estimated_thetas[,4], TRUE, FALSE) |> mean()

# 100%, not bad haha.
