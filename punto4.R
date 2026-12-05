source("utilities.R")

# =============================================================================
# Imagen RGB: modelo gaussiano multivariado
# Contaminación: Y_i = X_i + e_i,  e_i iid N_3(0, sigma0^2 I_3)
# =============================================================================
X0 <- readPNG("imagenes/astronaut_rgb.png")[, , 1:3]   # arreglo M x N x 3 en [0, 1]
M <- dim(X0)[1]; N <- dim(X0)[2]; P <- M * N
X0m <- rgb_a_mat(X0)                                    # P x 3: fila i = (R_i, G_i, B_i)

sigma0 <- 0.10
set.seed(2026)
Y <- contaminar_gauss(X0, sigma0)                       # sin recortar a [0, 1]
Ym <- rgb_a_mat(Y)

# Verificación del ruido simulado: e = Y - X0 debe tener media 0, de sigma0 por canal
# y no estar correlacionado entre canales (Sigma0 = sigma0^2 I_3)
e <- Ym - X0m
round(rbind(media = colMeans(e), de = apply(e, 2, sd)), 4)
round(cov(e), 5)                                        # estimación de Sigma0
sigma0^2 * diag(3)
round(cor(e), 4)

# Valores observados fuera de [0, 1] (se conservan para la inferencia)
round(rbind(menor_0 = colMeans(Ym < 0), mayor_1 = colMeans(Ym > 1)), 4)
range(Ym)

# Guardado: .rds (valores exactos, sin recortar, P x 3) para el MCMC; .png recortado solo para ver
dir.create("datos", showWarnings = FALSE)
sufijo <- sprintf("sigma%03d", round(100 * sigma0))
saveRDS(Ym, sprintf("datos/astronaut_contaminada_%s.rds", sufijo))
writePNG(pmin(pmax(Y, 0), 1), sprintf("datos/astronaut_contaminada_%s.png", sufijo))

# Comparación visual (recorte a [0, 1] solo para mostrar)
graficar_contam <- function() {
  par(mfrow = c(1, 2), mar = c(0.5, 0.5, 2.5, 0.5))
  mostrar_img(X0, "Original")
  mostrar_img(Y, bquote("Contaminada (" * sigma[0] == .(sigma0) * ")"))
}
graficar_contam()
pdf(sprintf("figuras/rgb_contaminacion_%s.pdf", sufijo), width = 8, height = 4.2)
graficar_contam(); dev.off()

# =============================================================================
# Punto 2. MCMC: Gibbs (X_i, mu, Omega, Sigma) + Metropolis-Hastings (lambda)
# =============================================================================
pre <- rgb_prep(M, N)

# Hiperparámetros (justificación en notas_informe.txt, sección 4.2)
hip <- list(nu_e = 5, S_e = 0.04 * diag(3),          # Sigma ~ IW_3(5, 0.04 I): E(Sigma) = 0.04 I (de 0.2)
            m_mu = rep(0.5, 3), V_mu = 0.25 * diag(3),  # mu ~ N_3(0.5 1, 0.25 I)
            nu_O = 4, S_O = diag(3),                  # Omega ~ W_3(4, I): E(Omega) = 4 I
            a_l = 1, b_l = 0.01)                      # lambda ~ G(1, 0.01): exponencial de media 100
delta   <- 0.02    # paso de MH para log(lambda) (con Omega fija)
delta_r <- 0.45    # paso del movimiento conjunto (lambda, Omega) sobre la cresta lambda * Omega
n_interno <- 5     # ciclos de Gibbs (X, Sigma, mu, Omega) por cada actualización de lambda
n_iter <- 6000; n_burn <- 1000

# Píxeles cuya traza se guarda (fila, columna) para intervalos de credibilidad (punto 3)
coord <- rbind(fondo = c(10, 80), pelo = c(12, 60), rostro = c(30, 55), cohete = c(40, 108),
               borde = c(78, 91), traje = c(80, 30), insignia = c(93, 43), casco = c(115, 100))
pix <- setNames((coord[, 2] - 1) * M + coord[, 1], rownames(coord))

# Tres cadenas con valores iniciales dispersos
plana <- matrix(colMeans(Ym), P, 3, byrow = TRUE)      # imagen de un solo color
cadenas <- list(
  c1 = list(X0 = Ym,    mu0 = rep(0.2, 3),  Om0 = solve(cov(Ym)), lam0 = 10,   Sig0 = 0.001 * diag(3), semilla = 401),
  c2 = list(X0 = Ym,    mu0 = colMeans(Ym), Om0 = diag(3),        lam0 = 500,  Sig0 = 0.01 * diag(3),  semilla = 402),
  c3 = list(X0 = plana, mu0 = rep(0.8, 3),  Om0 = 0.05 * diag(3), lam0 = 5000, Sig0 = 0.05 * diag(3),  semilla = 403))

archivo <- sprintf("datos/mcmc_rgb_%s.rds", sufijo)
if (file.exists(archivo)) {
  res <- readRDS(archivo)            # resultados guardados: no se vuelve a correr el MCMC
} else {
  comunes <- list(Y = Ym, pre = pre, n_iter = n_iter, n_burn = n_burn, delta = delta, delta_r = delta_r, n_interno = n_interno,
                  hip = hip, pix = pix)
  res <- correr_cadenas_rgb(cadenas, comunes)
  saveRDS(res, archivo)
}

# --- Diagnósticos de convergencia (después del calentamiento) ---
post <- lapply(res, function(r) r$traza[-(1:n_burn), ])
params <- setdiff(colnames(post$c1), c("acepta", "acepta_r"))
diag_tab <- t(sapply(params, function(v) {
  z <- lapply(post, function(m) m[, v])
  c(media = mean(unlist(z)), de = sd(unlist(z)), ESS = sum(sapply(z, ess)), Rhat = rhat(z))
}))
round(diag_tab, 4)
# Píxeles seleccionados (los 8 píxeles x 3 canales)
diag_pix <- do.call(rbind, lapply(names(pix), function(p) t(sapply(c("R", "G", "B"), function(k) {
  z <- lapply(res, function(r) r$traza_pix[-(1:n_burn), p, k])
  c(ESS = sum(sapply(z, ess)), Rhat = rhat(z))
}))))
rownames(diag_pix) <- paste(rep(names(pix), each = 3), c("R", "G", "B"))
round(range(diag_pix[, "Rhat"]), 4); round(range(diag_pix[, "ESS"]))
sapply(res, function(r) c(acept_MH_lambda = mean(r$traza[-(1:n_burn), "acepta"]),
                          acept_cresta = mean(r$traza[-(1:n_burn), "acepta_r"]),
                          seg_por_iter = r$segundos / n_iter))

# --- Figuras de convergencia ---
col_c <- c("#1b9e77", "#d95f02", "#7570b3")
graficar_conv_rgb <- function() {
  par(mfrow = c(2, 3), mar = c(4, 4.2, 2.5, 1))
  for (v in c("lambda", "Omega_GG", "Sigma_RR", "Sigma_GG", "mu_R")) {
    rango <- range(sapply(res, function(r) range(r$traza[-(1:100), v])))
    plot(NULL, xlim = c(1, n_iter), ylim = rango, xlab = "Iteración", ylab = v, main = paste("Traza de", v),
         log = if (v == "lambda") "y" else "")
    for (k in 1:3) lines(res[[k]]$traza[, v], col = col_c[k], lwd = 0.5)
    abline(v = n_burn, lty = 2)
  }
  legend("topright", legend = names(res), col = col_c, lwd = 2, bty = "n", cex = 0.8)
  acf(post$c2[, "lambda"], lag.max = 100, main = "ACF de lambda (cadena 2)")
}
graficar_conv_rgb()
pdf(sprintf("figuras/rgb_convergencia_%s.pdf", sufijo), width = 10, height = 6.5); graficar_conv_rgb(); dev.off()

# --- Sensibilidad a la previa de lambda ---
# La posterior de lambda (~1300) cae en la cola de G(1, 0.01) (media 100). Se repiten las
# mismas 3 cadenas (mismos valores iniciales, semillas e iteraciones) con una previa más vaga
# lambda ~ G(1, 0.0005) (media 2000) y se comparan lambda, Omega, lambda*Omega, Sigma y la restauración.
hip_vaga <- modifyList(hip, list(b_l = 0.0005))
archivo_s <- sprintf("datos/mcmc_rgb_%s_lambda_vaga.rds", sufijo)
if (file.exists(archivo_s)) {
  res_s <- readRDS(archivo_s)
} else {
  comunes_s <- list(Y = Ym, pre = pre, n_iter = n_iter, n_burn = n_burn, delta = delta, delta_r = delta_r,
                    n_interno = n_interno, hip = hip_vaga, pix = pix)
  res_s <- correr_cadenas_rgb(cadenas, comunes_s)
  saveRDS(res_s, archivo_s)
}
post_s <- lapply(res_s, function(r) r$traza[-(1:n_burn), ])
resumen_sens <- function(po) {
  f <- function(v) unlist(lapply(po, function(m) v(m)))
  vars <- list(lambda = function(m) m[, "lambda"],
               Omega_RR = function(m) m[, "Omega_RR"], Omega_GG = function(m) m[, "Omega_GG"],
               Omega_BB = function(m) m[, "Omega_BB"],
               lamOm_RR = function(m) m[, "lambda"] * m[, "Omega_RR"],
               lamOm_GG = function(m) m[, "lambda"] * m[, "Omega_GG"],
               lamOm_BB = function(m) m[, "lambda"] * m[, "Omega_BB"],
               Sigma_RR = function(m) m[, "Sigma_RR"], Sigma_GG = function(m) m[, "Sigma_GG"],
               Sigma_BB = function(m) m[, "Sigma_BB"])
  t(sapply(vars, function(v) { z <- f(v); c(media = mean(z), q025 = unname(quantile(z, 0.025)),
                                             q975 = unname(quantile(z, 0.975))) }))
}
sens_tab <- cbind(resumen_sens(post), resumen_sens(post_s))
colnames(sens_tab) <- paste(rep(c("G(1,0.01)", "G(1,0.0005)"), each = 3), colnames(sens_tab))
signif(sens_tab, 4)
rhat(lapply(post_s, function(m) m[, "lambda"])); sum(sapply(post_s, function(m) ess(m[, "lambda"])))
# Restauración: media posterior de X (promedio de las 3 cadenas) con cada previa
Xhat   <- Reduce(`+`, lapply(res,   `[[`, "media")) / length(res)
Xhat_s <- Reduce(`+`, lapply(res_s, `[[`, "media")) / length(res_s)
ecm <- function(Xh) c(colMeans((Xh - X0m)^2), total = mean((Xh - X0m)^2))
rbind(contaminada = ecm(Ym), `G(1,0.01)` = ecm(Xhat), `G(1,0.0005)` = ecm(Xhat_s))
max(abs(Xhat - Xhat_s))                                  # diferencia máxima entre restauraciones
