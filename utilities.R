library(Matrix)
library(png)

# Orden por columnas: el píxel (r, c) ocupa la posición i = (c - 1) M + r
img_a_vec <- function(X) as.vector(X)
vec_a_img <- function(x, M, N) matrix(x, M, N)
rgb_a_mat <- function(X) matrix(X, ncol = 3, dimnames = list(NULL, c("R", "G", "B")))  # P x 3
mat_a_rgb <- function(Xm, M, N) array(Xm, c(M, N, 3))

# Grafo de 4 vecinos: aristas, adyacencia A, grados d y Laplaciana L = D - A
grafo_grilla <- function(M, N) {
  idx <- matrix(1:(M * N), M, N)
  E <- rbind(cbind(as.vector(idx[-M, ]), as.vector(idx[-1, ])),   # vecino de abajo
             cbind(as.vector(idx[, -N]), as.vector(idx[, -1])))   # vecino derecho
  A <- sparseMatrix(c(E[, 1], E[, 2]), c(E[, 2], E[, 1]), x = 1, dims = c(M * N, M * N))
  d <- rowSums(A)
  list(E = E, A = A, d = d, L = Diagonal(x = d) - A)
}

# Contaminación binaria: cada píxel cambia de signo de forma independiente con probabilidad rho
contaminar_bin <- function(x, rho) x * (1 - 2 * rbinom(length(x), 1, rho))

# Contaminación gaussiana: Y = X + e, e iid N(0, sigma^2) en cada valor (píxel y canal).
# Sirve para matrices (grises) y arreglos M x N x 3 (RGB). No se recorta a [0, 1].
contaminar_gauss <- function(X, sigma) X + array(rnorm(length(X), 0, sigma), dim(X))

# Muestra una imagen (matriz o arreglo RGB); recorta a [0, 1] solo para visualizar
mostrar_img <- function(X, titulo = "") {
      plot(as.raster(pmin(pmax(X, 0), 1)))
  title(titulo)
}

# ---------------------------------------------------------------------------
# Modelo de Ising
# ---------------------------------------------------------------------------
# Coloreado de tablero: con 4 vecinos cada arista une un píxel "negro" (r + c par) con uno
# "blanco", así que los píxeles de un mismo color son condicionalmente independientes dado
# el otro color y pueden actualizarse todos a la vez (Gibbs por bloques, exacto).
ising_prep <- function(M, N, g = grafo_grilla(M, N)) {
  P <- M * N
  negro <- which((row(matrix(0, M, N)) + col(matrix(0, M, N))) %% 2 == 0)
  blanco <- setdiff(seq_len(P), negro)
  list(P = P, nE = nrow(g$E), b = negro, w = blanco, Ab = g$A[negro, ], Aw = g$A[blanco, ])
}

# S(x) = sum_{i~j} x_i x_j: cada arista tiene exactamente un extremo negro
S_ising <- function(x, pre) sum(x[pre$b] * (pre$Ab %*% x)@x)

# Un barrido de Gibbs = dos medios barridos vectorizados (negros y luego blancos).
# Pr(X_i = +1 | .) = 1 / (1 + exp{-2(beta s_i + gam y_i)}) solo toma 18 valores
# (s_i en -4..4, y_i = ±1): se precalculan en una tabla y se indexan con s_i + 5 + off,
# donde off = 9 si y_i = +1 y 0 si y_i = -1. Con gam = 0 es el Ising sin datos.
barrido_gibbs <- function(x, beta, gam, pre, off_b = 0, off_w = 0) {
  tab <- 1 / (1 + exp(-2 * (beta * (-4:4) + rep(c(-gam, gam), each = 9))))
  s <- (pre$Ab %*% x)@x
  x[pre$b] <- 2 * (runif(length(pre$b)) < tab[s + 5 + off_b]) - 1
  s <- (pre$Aw %*% x)@x
  x[pre$w] <- 2 * (runif(length(pre$w)) < tab[s + 5 + off_w]) - 1
  x
}

# MCMC: Gibbs para x y rho, algoritmo de intercambio aproximado (K barridos) para beta.
# Previas: beta ~ G(a_b, b_b) (tasa), rho ~ Beta(a_r, b_r) truncada en (0, 1/2).
# Guarda las trazas de beta, rho, S(x), n_d y la aceptación, y acumula 1(x_i = +1)
# después del calentamiento para estimar pi_i = Pr(X_i = +1 | y).
mcmc_ising <- function(y, pre, n_iter, n_burn, K, delta, a_b, b_b, a_r, b_r,
                       beta0, rho0, x0 = y, semilla) {
  set.seed(semilla)
  P <- pre$P; x <- x0; beta <- beta0; rho <- rho0
  off_b <- 9 * (y[pre$b] == 1); off_w <- 9 * (y[pre$w] == 1)
  traza <- matrix(NA_real_, n_iter, 5, dimnames = list(NULL, c("beta", "rho", "S", "nd", "acepta")))
  cuenta <- numeric(P)
  t0 <- proc.time()[3]
  for (t in seq_len(n_iter)) {
    # 1. Imagen: un barrido de Gibbs bajo p(x | beta, rho, y)
    x <- barrido_gibbs(x, beta, 0.5 * log((1 - rho) / rho), pre, off_b, off_w)
    # 2. rho | x, y ~ Beta(a_r + n_d, b_r + P - n_d) truncada en (0, 1/2), por inversión
    nd <- sum(x != y)
    a1 <- a_r + nd; b1 <- b_r + P - nd
    rho <- qbeta(runif(1) * pbeta(0.5, a1, b1), a1, b1)
    # 3. beta: intercambio aproximado; x* se simula con K barridos desde el x actual
    Sx <- S_ising(x, pre)
    acepta <- 0
    b_prop <- beta + delta * rnorm(1)
    if (b_prop > 0) {
      xs <- x
      for (k in seq_len(K)) xs <- barrido_gibbs(xs, b_prop, 0, pre)
      log_alfa <- dgamma(b_prop, a_b, b_b, log = TRUE) - dgamma(beta, a_b, b_b, log = TRUE) +
        (b_prop - beta) * (Sx - S_ising(xs, pre))
      if (log(runif(1)) < log_alfa) { beta <- b_prop; acepta <- 1 }
    }
    traza[t, ] <- c(beta, rho, Sx, nd, acepta)
    if (t > n_burn) cuenta <- cuenta + (x == 1)
  }
  list(traza = traza, pi = cuenta / (n_iter - n_burn), x_final = x, n_burn = n_burn,
       segundos = unname(proc.time()[3] - t0))
}

# ---------------------------------------------------------------------------
# Diagnósticos de convergencia (implementación propia, sin paquetes externos)
# ---------------------------------------------------------------------------
# Tamaño efectivo de muestra con la secuencia inicial monótona positiva de Geyer (1992)
ess <- function(z) {
  n <- length(z)
  if (var(z) == 0) return(NA_real_)
  r <- acf(z, lag.max = min(n - 1, 2000), plot = FALSE)$acf[, 1, 1]   # rezagos 0, 1, 2, ...
  m <- floor(length(r) / 2)
  G <- r[2 * seq_len(m) - 1] + r[2 * seq_len(m)]                       # Gamma_k = r_2k + r_2k+1
  k <- which(G <= 0)[1]; if (!is.na(k)) G <- G[seq_len(k - 1)]
  tau <- -1 + 2 * sum(cummin(G))
  n / max(tau, 1e-8)
}

# R-hat de Gelman-Rubin con cadenas divididas a la mitad (Gelman et al., 2013)
rhat <- function(cadenas) {
  n <- floor(min(lengths(cadenas)) / 2)
  sp <- do.call(cbind, lapply(cadenas, function(z) cbind(z[1:n], z[(n + 1):(2 * n)])))
  W <- mean(apply(sp, 2, var)); B <- n * var(colMeans(sp))
  sqrt(((n - 1) / n * W + B / n) / W)
}

# Corre varias cadenas (lista de argumentos de mcmc_ising) en paralelo, una por núcleo.
# Cada cadena fija su propia semilla, así que el resultado no depende del paralelismo.
correr_cadenas <- function(trabajos, comunes) {
  cl <- parallel::makeCluster(min(length(trabajos), parallel::detectCores() - 1))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl, setwd, getwd())
  parallel::clusterEvalQ(cl, suppressMessages(source("utilities.R")))
  parallel::parLapply(cl, trabajos, function(tr, comunes) do.call(mcmc_ising, c(comunes, tr)), comunes)
}


# Mapa de una cantidad por píxel (matriz M x N) con barra de color a la derecha
mostrar_mapa <- function(Z, titulo = "", col = hcl.colors(100, "viridis"), zlim = range(Z)) {
  M <- nrow(Z); N <- ncol(Z)
  image(1:N, 1:M, t(Z[M:1, ]), col = col, zlim = zlim, asp = 1, axes = FALSE,
        xlab = "", ylab = "", main = titulo)
  y_b <- seq(1, M, length.out = length(col) + 1)          # barra de color
  rect(N + 4, y_b[-length(y_b)], N + 10, y_b[-1], col = col, border = NA, xpd = TRUE)
  marcas <- pretty(zlim, 4); marcas <- marcas[marcas >= zlim[1] & marcas <= zlim[2]]
  text(N + 12, 1 + (marcas - zlim[1]) / diff(zlim) * (M - 1), format(marcas), adj = 0, cex = 0.75, xpd = NA)
}

# pi_i = Pr(X_i = +1 | y, beta, rho) con beta y rho FIJOS (Gibbs por tablero): sirve para
# estudiar el efecto de beta sobre la restauración. Devuelve la proporción de barridos con x_i = +1.
pi_beta_fijo <- function(y, beta, rho, pre, n_barr = 1500, n_burn = 300, semilla = 1) {
  set.seed(semilla)
  off_b <- 9 * (y[pre$b] == 1); off_w <- 9 * (y[pre$w] == 1)
  gam <- 0.5 * log((1 - rho) / rho); x <- y; cuenta <- numeric(pre$P)
  for (t in seq_len(n_barr)) {
    x <- barrido_gibbs(x, beta, gam, pre, off_b, off_w)
    if (t > n_burn) cuenta <- cuenta + (x == 1)
  }
  cuenta / (n_barr - n_burn)
}

# ---------------------------------------------------------------------------
# Modelo GMRF multivariado (RGB)
# ---------------------------------------------------------------------------
# Matrices de datos P x 3 (fila i = x_i^T = (R_i, G_i, B_i)); el vector del modelo es vec(t(X)).
# Preparación: tablero de ajedrez (como en Ising) y, dentro de cada color, grupos de píxeles con
# el mismo número de vecinos d (2, 3 o 4): la precisión condicional Lambda_i = Sigma^-1 + (1 + lambda d_i) Omega
# solo depende de d_i, así que basta factorizar 3 matrices 3 x 3 por barrido.
# Para log|I + lambda L| se hace el análisis simbólico de Cholesky una vez y luego solo se actualiza.
rgb_prep <- function(M, N, g = grafo_grilla(M, N)) {
  P <- M * N
  negro <- which((row(matrix(0, M, N)) + col(matrix(0, M, N))) %% 2 == 0)
  colores <- list(negro, setdiff(seq_len(P), negro))
  bloques <- lapply(colores, function(idx) list(A = g$A[idx, ], grupos = split(seq_along(idx), g$d[idx]),
                                                 d = sort(unique(g$d[idx])), idx = idx))
  Ls <- forceSymmetric(g$L); I <- Diagonal(P)
  list(P = P, E = g$E, bloques = bloques, Ls = Ls, I = I,
       chol = Cholesky(I + Ls, perm = TRUE, LDL = FALSE, super = FALSE))
}

# log|I + lambda L| por Cholesky disperso (reutiliza el análisis simbólico), sin invertir la matriz
logdet_IL <- function(lambda, pre)
  as.numeric(determinant(update(pre$chol, pre$I + lambda * pre$Ls), sqrt = FALSE)$modulus)

# Un barrido de Gibbs por tablero: X_i | resto ~ N_3(Lambda_i^-1 b_i, Lambda_i^-1),
# b_i = Sigma^-1 y_i + Omega (mu + lambda s_i). En forma de filas: b_i^T = y_i^T Sigma^-1 + (mu + lambda s_i)^T Omega.
barrido_rgb <- function(X, Y, mu, Om, lam, Sinv, pre) {
  for (bl in pre$bloques) {
    S <- as.matrix(bl$A %*% X)                                    # sumas de vecinos s_i (filas)
    B <- Y[bl$idx, , drop = FALSE] %*% Sinv + (rep(1, nrow(S)) %o% mu + lam * S) %*% Om
    for (k in seq_along(bl$d)) {
      filas <- bl$grupos[[k]]
      U <- chol(Sinv + (1 + lam * bl$d[k]) * Om)                  # Lambda = U^T U
      Ui <- backsolve(U, diag(3))                                 # U^-1
      Z <- matrix(rnorm(3 * length(filas)), ncol = 3)
      # media: b^T Lambda^-1 = b^T U^-1 U^-T ;  ruido: z^T U^-T ~ N(0, Lambda^-1)
      X[bl$idx[filas], ] <- (B[filas, , drop = FALSE] %*% Ui + Z) %*% t(Ui)
    }
  }
  X
}

# MCMC del GMRF multivariado. Gibbs: X, Sigma, mu, Omega; Metropolis-Hastings: lambda con paseo
# aleatorio en log(lambda). Previas: Sigma ~ IW(nu_e, S_e), mu ~ N(m_mu, V_mu), Omega ~ W(nu_O, S_O),
# lambda ~ G(a_l, b_l). Guarda trazas de los parámetros y de los píxeles `pix`, y acumula sumas de
# x y x^2 después del calentamiento (medias y desviaciones posteriores por píxel y canal).
# delta_r > 0 agrega un movimiento MH conjunto sobre la "cresta" (lambda, Omega): lambda* = lambda e^u,
# Omega* = Omega e^-u (deja fijo lambda * Omega), con jacobiano e^{-5u} (1 coordenada x e^u, 6 x e^-u).
# n_interno: ciclos de Gibbs (X, Sigma, mu, Omega) por iteración; mejora la mezcla de Sigma a bajo costo.
mcmc_rgb <- function(Y, pre, n_iter, n_burn, delta, hip, X0, mu0, Om0, lam0, Sig0, pix, semilla,
                     delta_r = 0, n_interno = 1) {
  set.seed(semilla)
  P <- pre$P; E <- pre$E; X <- X0; mu <- mu0; Om <- Om0; lam <- lam0; Sig <- Sig0
  Vinv <- solve(hip$V_mu); SOinv <- solve(hip$S_O)
  ld_actual <- logdet_IL(lam, pre)
  # log p(lambda, Omega | x, mu) salvo constante (posterior conjunta (5) restringida a lambda y Omega)
  lp_OL <- function(lam, Om, ld, C, D)
    (hip$nu_O + P - 4) / 2 * as.numeric(determinant(Om)$modulus) - 0.5 * sum((SOinv + C + lam * D) * Om) +
    (hip$a_l - 1) * log(lam) - hip$b_l * lam + 1.5 * ld
  nom_m <- c("R", "G", "B"); nom_s <- c("RR", "GG", "BB", "RG", "RB", "GB"); sup <- cbind(c(1,2,3,1,1,2), c(1,2,3,2,3,3))
  traza <- matrix(NA_real_, n_iter, 3 + 6 + 6 + 3, dimnames = list(NULL,
             c(paste0("mu_", nom_m), paste0("Sigma_", nom_s), paste0("Omega_", nom_s), "lambda", "acepta",
               "acepta_r")))
  traza_pix <- array(NA_real_, c(n_iter, length(pix), 3), dimnames = list(NULL, names(pix), nom_m))
  suma <- suma2 <- matrix(0, P, 3)
  t0 <- proc.time()[3]
  for (t in seq_len(n_iter)) {
    # Pasos 1-4 (Gibbs, baratos) se repiten n_interno veces por cada actualización de lambda (cara)
    for (k in seq_len(n_interno)) {
      # 1. X: un barrido de Gibbs por tablero
      X <- barrido_rgb(X, Y, mu, Om, lam, solve(Sig), pre)
      # 2. Sigma | X, Y ~ IW(nu_e + P, S_e + sum (y_i - x_i)(y_i - x_i)^T)
      Sig <- solve(rWishart(1, hip$nu_e + P, solve(hip$S_e + crossprod(Y - X)))[, , 1])
      # 3. mu | X, Omega ~ N((V^-1 + P Omega)^-1 (V^-1 m + P Omega xbar), (V^-1 + P Omega)^-1)
      Vs <- solve(Vinv + P * Om)
      mu <- drop(Vs %*% (Vinv %*% hip$m_mu + P * Om %*% colMeans(X)) + t(chol(Vs)) %*% rnorm(3))
      # 4. Omega | X, mu, lambda ~ W(nu_O + P, (S_O^-1 + C + lambda D)^-1)
      C <- crossprod(sweep(X, 2, mu)); D <- crossprod(X[E[, 1], ] - X[E[, 2], ])
      Om <- rWishart(1, hip$nu_O + P, solve(SOinv + C + lam * D))[, , 1]
    }
    # 5. lambda: MH con lambda* = lambda exp(delta z); el jacobiano del cambio a log aporta log(lambda*/lambda)
    trOD <- sum(Om * D)                                            # tr(Omega D), ambas simétricas
    lam_p <- lam * exp(delta * rnorm(1)); ld_p <- logdet_IL(lam_p, pre)
    log_alfa <- (hip$a_l - 1) * (log(lam_p) - log(lam)) + 1.5 * (ld_p - ld_actual) -
                (lam_p - lam) * (hip$b_l + 0.5 * trOD) + log(lam_p) - log(lam)
    acepta <- 0
    if (log(runif(1)) < log_alfa) { lam <- lam_p; ld_actual <- ld_p; acepta <- 1 }
    # 6. Movimiento conjunto sobre la cresta lambda * Omega = constante
    acepta_r <- NA
    if (delta_r > 0) {
      u <- delta_r * rnorm(1); lam_r <- lam * exp(u); Om_r <- Om * exp(-u); ld_r <- logdet_IL(lam_r, pre)
      log_alfa_r <- lp_OL(lam_r, Om_r, ld_r, C, D) - lp_OL(lam, Om, ld_actual, C, D) - 5 * u
      acepta_r <- 0
      if (log(runif(1)) < log_alfa_r) { lam <- lam_r; Om <- Om_r; ld_actual <- ld_r; acepta_r <- 1 }
    }
    traza[t, ] <- c(mu, Sig[sup], Om[sup], lam, acepta, acepta_r)
    traza_pix[t, , ] <- X[pix, ]
    if (t > n_burn) { suma <- suma + X; suma2 <- suma2 + X^2 }
  }
  n <- n_iter - n_burn
  list(traza = traza, traza_pix = traza_pix, media = suma / n, sd = sqrt(pmax(suma2 / n - (suma / n)^2, 0)),
       X_final = X, n_burn = n_burn, segundos = unname(proc.time()[3] - t0))
}

# Corre varias cadenas de mcmc_rgb en paralelo (cada una con su semilla)
correr_cadenas_rgb <- function(trabajos, comunes) {
  cl <- parallel::makeCluster(min(length(trabajos), parallel::detectCores() - 1))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl, setwd, getwd())
  parallel::clusterEvalQ(cl, suppressMessages(source("utilities.R")))
  parallel::parLapply(cl, trabajos, function(tr, comunes) do.call(mcmc_rgb, c(comunes, tr)), comunes)
}
