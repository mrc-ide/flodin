sir_ode <- quote({
  deriv(S) <- -beta * S * I / N
  deriv(I) <- beta * S * I / N - gamma * I
  deriv(R) <- gamma * I
  initial(S) <- N - 1
  initial(I) <- 1
  initial(R) <- 0
  N <- parameter(1000)
  beta <- parameter(0.2)
  gamma <- parameter(0.1)
})

seadrs_ode <- quote({
  deriv(S) <- mu * N - beta * S * (D + A) / N + omega * R - mu * S
  deriv(E) <- beta * S * (D + A) / N - sigma * E - mu * E
  deriv(D) <- p * sigma * E - gD * D - mu * D
  deriv(A) <- (1 - p) * sigma * E - gA * A - mu * A
  deriv(R) <- gD * D + gA * A - omega * R - mu * R
  initial(S) <- N - 1
  initial(E) <- 0
  initial(D) <- 1
  initial(A) <- 0
  initial(R) <- 0
  N <- parameter()
  beta <- parameter()
  sigma <- parameter()
  p <- parameter()
  gD <- parameter()
  gA <- parameter()
  omega <- parameter()
  mu <- parameter()
})

seadrs_discrete <- quote({
  update(S) <- S - n_SE + n_RS
  update(E) <- E + n_SE - n_E
  update(D) <- D + n_ED - n_DR
  update(A) <- A + n_EA - n_AR
  update(R) <- R + n_DR + n_AR - n_RS
  initial(S) <- 1000
  initial(E) <- 0
  initial(D) <- 1
  initial(A) <- 0
  initial(R) <- 0
  p_SE <- 1 - exp(-beta * (D + A) / 1000 * dt)
  n_SE <- Binomial(S, p_SE)
  n_E <- Binomial(E, 1 - exp(-sigma * dt))
  n_ED <- Binomial(n_E, p)
  n_EA <- n_E - n_ED
  n_DR <- Binomial(D, 1 - exp(-gD * dt))
  n_AR <- Binomial(A, 1 - exp(-gA * dt))
  n_RS <- Binomial(R, 1 - exp(-omega * dt))
  beta <- parameter()
  sigma <- parameter()
  p <- parameter()
  gD <- parameter()
  gA <- parameter()
  omega <- parameter()
})

sir_age <- quote({
  update(S[]) <- S[i] - n_SI[i]
  update(I[]) <- I[i] + n_SI[i] - n_IR[i]
  update(R[]) <- R[i] + n_IR[i]
  initial(S[]) <- S0[i]
  initial(I[]) <- I0[i]
  initial(R[]) <- 0
  p_SI[] <- 1 - exp(-beta * sum(I) / sum(S0) * dt)
  n_SI[] <- Binomial(S[i], p_SI[i])
  n_IR[] <- Binomial(I[i], 1 - exp(-gamma * dt))
  S0 <- parameter()
  I0 <- parameter()
  beta <- parameter()
  gamma <- parameter()
  n_age <- parameter()
  dim(S, I, R, S0, I0, p_SI, n_SI, n_IR) <- n_age
})


## Flows as a sorted plain data.frame, for order-independent comparison
flows_of <- function(model) {
  f <- eval(bquote(flodin_flows(.(model))))
  f <- f[order(f$from, f$to, na.last = TRUE), ]
  rownames(f) <- NULL
  f
}


## Models written with Greek-letter parameters, as is conventional, so
## labels are drawn as Greek symbols
seir_greek <- quote({
  deriv(S) <- mu * N - lambda * S - mu * S
  deriv(E) <- lambda * S - sigma * E - mu * E
  deriv(I) <- sigma * E - gamma * I - mu * I
  deriv(R) <- gamma * I - mu * R
  initial(S) <- N - 1
  initial(E) <- 0
  initial(I) <- 1
  initial(R) <- 0
  lambda <- beta * I / N
  N <- parameter(1000)
  beta <- parameter(0.4)
  sigma <- parameter(0.2)
  gamma <- parameter(0.1)
  mu <- parameter(0.01)
})

sirs_vaccine_greek <- quote({
  update(S) <- S - n_SI - n_SV + n_RS + n_VS
  update(I) <- I + n_SI - n_IR
  update(R) <- R + n_IR - n_RS
  update(V) <- V + n_SV - n_VS
  initial(S) <- 990
  initial(I) <- 10
  initial(R) <- 0
  initial(V) <- 0
  lambda <- beta * I / 1000
  n_S <- Binomial(S, 1 - exp(-(lambda + nu) * dt))
  n_SI <- Binomial(n_S, lambda / (lambda + nu))
  n_SV <- n_S - n_SI
  n_IR <- Binomial(I, 1 - exp(-gamma * dt))
  n_RS <- Binomial(R, 1 - exp(-omega * dt))
  n_VS <- Binomial(V, 1 - exp(-delta * dt))
  beta <- parameter(0.4)
  gamma <- parameter(0.1)
  nu <- parameter(0.01)
  omega <- parameter(0.005)
  delta <- parameter(0.002)
})

seir_age_greek <- quote({
  deriv(S[]) <- -lambda[i] * S[i]
  deriv(E[]) <- lambda[i] * S[i] - sigma * E[i]
  deriv(I[]) <- sigma * E[i] - gamma * I[i]
  deriv(R[]) <- gamma * I[i]
  initial(S[]) <- S0[i]
  initial(E[]) <- 0
  initial(I[]) <- I0[i]
  initial(R[]) <- 0
  s_ij[, ] <- m[i, j] * I[j]
  lambda[] <- beta * sum(s_ij[i, ])
  S0 <- parameter()
  I0 <- parameter()
  m <- parameter()
  beta <- parameter()
  sigma <- parameter()
  gamma <- parameter()
  n_age <- parameter()
  dim(S, E, I, R, S0, I0, lambda) <- n_age
  dim(m, s_ij) <- c(n_age, n_age)
})


flowdf <- function(from, to, rate) {
  data.frame(from = from, to = to, term = rate, rate = rate,
             frac = NA_character_)
}


## Strata linked by flows between them (ageing): S[i] ages into S[i + 1]
ageing_discrete <- quote({
  update(S[1]) <- S[1] - n_SI[1] - n_ageS[1]
  update(S[2:n_age]) <- S[i] - n_SI[i] - n_ageS[i] + n_ageS[i - 1]
  update(I[1]) <- I[1] + n_SI[1] - n_IR[1] - n_ageI[1]
  update(I[2:n_age]) <- I[i] + n_SI[i] - n_IR[i] - n_ageI[i] + n_ageI[i - 1]
  update(R[1]) <- R[1] + n_IR[1] - n_ageR[1]
  update(R[2:n_age]) <- R[i] + n_IR[i] - n_ageR[i] + n_ageR[i - 1]
  initial(S[]) <- 100
  initial(I[]) <- 1
  initial(R[]) <- 0
  lambda <- beta * sum(I) / sum(S0)
  n_SI[] <- Binomial(S[i], 1 - exp(-lambda * dt))
  n_IR[] <- Binomial(I[i], 1 - exp(-gamma * dt))
  n_ageS[] <- Binomial(S[i] - n_SI[i], 1 - exp(-alpha * dt))
  n_ageI[] <- Binomial(I[i] - n_IR[i], 1 - exp(-alpha * dt))
  n_ageR[] <- Binomial(R[i], 1 - exp(-alpha * dt))
  S0 <- parameter()
  beta <- parameter()
  gamma <- parameter()
  alpha <- parameter()
  n_age <- parameter()
  dim(S, I, R, S0, n_SI, n_IR, n_ageS, n_ageI, n_ageR) <- n_age
})

ageing_ode <- quote({
  deriv(S[1]) <- -lambda * S[1] - alpha * S[1] - mu * S[1]
  deriv(S[2:n_age]) <- -lambda * S[i] + alpha * S[i - 1] - alpha * S[i] - mu * S[i]
  deriv(E[1]) <- lambda * S[1] - sigma * E[1] - alpha * E[1] - mu * E[1]
  deriv(E[2:n_age]) <- lambda * S[i] - sigma * E[i] + alpha * E[i - 1] - alpha * E[i] - mu * E[i]
  deriv(D[1]) <- p * sigma * E[1] - gamma * D[1] - alpha * D[1] - mu * D[1]
  deriv(D[2:n_age]) <- p * sigma * E[i] - gamma * D[i] + alpha * D[i - 1] - alpha * D[i] - mu * D[i]
  deriv(A[1]) <- (1 - p) * sigma * E[1] - gamma * A[1] - alpha * A[1] - mu * A[1]
  deriv(A[2:n_age]) <- (1 - p) * sigma * E[i] - gamma * A[i] + alpha * A[i - 1] - alpha * A[i] - mu * A[i]
  deriv(R[1]) <- gamma * D[1] + gamma * A[1] - alpha * R[1] - mu * R[1]
  deriv(R[2:n_age]) <- gamma * D[i] + gamma * A[i] + alpha * R[i - 1] - alpha * R[i] - mu * R[i]
  initial(S[]) <- 100
  initial(E[]) <- 0
  initial(D[]) <- 1
  initial(A[]) <- 0
  initial(R[]) <- 0
  lambda <- beta * (sum(D) + sum(A)) / N
  N <- parameter()
  beta <- parameter()
  sigma <- parameter()
  p <- parameter()
  gamma <- parameter()
  alpha <- parameter()
  mu <- parameter()
  n_age <- parameter()
  dim(S, E, D, A, R) <- n_age
})


## Generated code with the entries of its `labels` and `rates` lists
## written in where they are used, so tests can check what each node and
## flow is labelled with
inline_labels <- function(code) {
  lines <- strsplit(code, "\n")[[1]]
  for (obj in c("rates", "labels")) {
    start <- match(sprintf("  %s <- list(", obj), lines)
    if (is.na(start)) {
      next
    }
    end <- start + match("  )", lines[-seq_len(start)])
    entries <- lines[seq(start + 1, end - 1)]
    m <- regmatches(entries, regexec("^    ([^ ]+) = (.*?),?$", entries))
    ids <- vapply(m, `[[`, "", 2)
    values <- vapply(m, `[[`, "", 3)
    for (k in order(-nchar(ids))) {
      if (ids[[k]] == ".strata") {
        texts <- eval(str2lang(values[[k]]))
        for (j in seq_along(texts)) {
          code <- gsub(sprintf("labels$.strata[[%d]]", j), deparse(texts[[j]]),
                       code, fixed = TRUE)
        }
        code <- gsub("labels$.strata", values[[k]], code, fixed = TRUE)
      } else {
        code <- gsub(sprintf("\\b%s\\$%s\\b", obj, ids[[k]]), values[[k]],
                     code, perl = TRUE)
      }
    }
  }
  code
}


## Outputs: incidence of a flow, prevalence of a compartment, and one
## that measures neither
sir_outputs <- quote({
  deriv(S) <- -beta * S * I / N
  deriv(I) <- beta * S * I / N - gamma * I
  deriv(R) <- gamma * I
  output(incidence) <- beta * S * I / N
  output(prevalence) <- I / N
  output(total) <- N
  initial(S) <- N - 1
  initial(I) <- 1
  initial(R) <- 0
  N <- parameter(1000)
  beta <- parameter(0.2)
  gamma <- parameter(0.1)
})


## Counters of flows in a discrete-time model: reset each step (inc,
## cases), counting a flow that is then split (prog), and counting a
## flow back up the chain (waned)
seadrs_counters <- quote({
  update(S) <- S - n_SE + n_RS
  update(E) <- E + n_SE - n_E
  update(D) <- D + n_ED - n_DR
  update(A) <- A + n_EA - n_AR
  update(R) <- R + n_DR + n_AR - n_RS
  update(inc) <- inc + n_SE
  update(cases) <- cases + n_ED
  update(waned) <- waned + n_RS
  update(prog) <- prog + n_E
  initial(inc, zero_every = 1) <- 0
  initial(cases, zero_every = 1) <- 0
  initial(waned) <- 0
  initial(prog) <- 0
  initial(S) <- 990
  initial(E) <- 0
  initial(D) <- 10
  initial(A) <- 0
  initial(R) <- 0
  n_SE <- Binomial(S, 1 - exp(-beta * (D + A) / 1000 * dt))
  n_E <- Binomial(E, 1 - exp(-sigma * dt))
  n_ED <- Binomial(n_E, p)
  n_EA <- n_E - n_ED
  n_DR <- Binomial(D, 1 - exp(-gamma * dt))
  n_AR <- Binomial(A, 1 - exp(-gamma * dt))
  n_RS <- Binomial(R, 1 - exp(-omega * dt))
  beta <- parameter(0.2)
  sigma <- parameter()
  p <- parameter()
  gamma <- parameter(0.1)
  omega <- parameter()
})


## Imports into I, vaccination giving immunity (S -> R, past E and I),
## and I either recovering (in line) or dying (off below); outputs of two flows (into R), two
## compartments (E and I) and an import
outputs_spread <- quote({
  deriv(S) <- -beta * S * I / N - nu * S
  deriv(E) <- beta * S * I / N - sigma * E
  deriv(I) <- sigma * E + iota - gamma * I - mu * I
  deriv(R) <- gamma * I + nu * S
  deriv(D) <- mu * I
  output(immunised) <- nu * S + gamma * I
  output(infected) <- E + I
  output(imported) <- iota
  initial(S) <- 999
  initial(E) <- 0
  initial(I) <- 1
  initial(R) <- 0
  initial(D) <- 0
  N <- parameter(1000)
  beta <- parameter(0.2)
  sigma <- parameter(0.2)
  gamma <- parameter(0.1)
  mu <- parameter(0.01)
  nu <- parameter(0.01)
  iota <- parameter(0.1)
})


## Vaccination moves people without symptoms (S, E and R) to the
## vaccinated stratum, so it is drawn from each of those rather than
## shared by all
vaccinating_some <- quote({
  deriv(S[1]) <- -lambda[1] * S[1] - nu * S[1]
  deriv(S[2]) <- -lambda[2] * S[2] + nu * S[1]
  deriv(E[1]) <- lambda[1] * S[1] - sigma * E[1] - nu * E[1]
  deriv(E[2]) <- lambda[2] * S[2] - sigma * E[2] + nu * E[1]
  deriv(I[]) <- sigma * E[i] - gamma * I[i]
  deriv(R[1]) <- gamma * I[1] - nu * R[1]
  deriv(R[2]) <- gamma * I[2] + nu * R[1]
  initial(S[]) <- 999
  initial(E[]) <- 0
  initial(I[]) <- 1
  initial(R[]) <- 0
  lambda[] <- beta * (1 - eff[i]) * sum(I) / N
  eff <- parameter()
  N <- parameter(1000)
  beta <- parameter(0.2)
  sigma <- parameter(0.2)
  gamma <- parameter(0.1)
  nu <- parameter(0.01)
  dim(S, E, I, R, lambda, eff) <- 2
})



## sirs_vaccine_greek in continuous time
sirs_vaccine <- quote({
  deriv(S) <- -lambda * S - nu * S + omega * R + delta * V
  deriv(I) <- lambda * S - gamma * I
  deriv(R) <- gamma * I - omega * R
  deriv(V) <- nu * S - delta * V
  initial(S) <- 990
  initial(I) <- 10
  initial(R) <- 0
  initial(V) <- 0
  lambda <- beta * I / 1000
  beta <- parameter(0.4)
  gamma <- parameter(0.1)
  nu <- parameter(0.01)
  omega <- parameter(0.005)
  delta <- parameter(0.002)
})

## Vaccination straight from S to R, past I on the main row
sir_vaccine_direct <- quote({
  deriv(S) <- -beta * S * I / N - nu * S
  deriv(I) <- beta * S * I / N - gamma * I
  deriv(R) <- gamma * I + nu * S
  initial(S) <- 999
  initial(I) <- 1
  initial(R) <- 0
  N <- parameter(1000)
  beta <- parameter(0.2)
  gamma <- parameter(0.1)
  nu <- parameter(0.01)
})
