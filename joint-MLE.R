options(scipen=999)
source("helpers.R")

a <- 1 # discrimination parameter
deltas <- c(-1.9,-0.6,-0.25,0.3,0.45)

deltas <- rep(deltas, times=8)
person_thetas <- rep(c(-1.5, -1, -0.25, 0, 0.25), each=20)

item_responses <- generate_person_responses(person_thetas, deltas) |> t()
# save(item_responses, file="items.rData")

# JMLE algorithm
# Start with generic person estimates and use these to estimate item parameters.
# Then, use the updated item parameter estimates to estimate person parameters.
# Store results, check threshold, and iterate if necessary until convergence.

# here, the thetas are assumed known and we're estimating item parameters
llike_deltas <- function(d, x, theta, a) {
  p <- (1+exp(-a*(theta - d)))^(-1)
  sum(x*log(p) + (1-x)*log(1-p))
}

# here, the deltas are assumed known and we're estimating person parameters
llike_thetas <- function(theta, x, d, a) {
  p <- (1+exp(-a*(theta - d)))^(-1)
  sum(x*log(p) + (1-x)*log(1-p))
}

current_thetas <- rep(0, length(person_thetas))
current_deltas <- rep(0, length(deltas))
threshold <- 1e-4
iters <- 0
max_iters <- 25
obj_val <- 0

while(iters < max_iters) {
  items_est <- optim(current_deltas, llike_deltas, control=list(fnscale=-1), hessian=TRUE, 
                     method="L-BFGS-B", lower=-4, upper=4, x=item_responses, theta=current_thetas, a=a)
  
  current_deltas <- items_est$par
  
  person_est <- optim(current_thetas, llike_thetas, control=list(fnscale=-1), hessian=TRUE, 
                      method="L-BFGS-B", lower=-4, upper=4, x=item_responses, d=current_deltas, a=a)
  
  current_thetas <- person_est$par
  
  print(items_est$value - obj_val)
  
  # check the value of the objective function to see if it has changed enough to keep going.
  if(abs(items_est$value - obj_val) < threshold) {
    break # get out of the loop
  } else {
    obj_val <- items_est$value
  }
  
  iters <- iters + 1
}

current_thetas
current_deltas
