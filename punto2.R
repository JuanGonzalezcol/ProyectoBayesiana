source("utilities.R")

# Imagen original: negro (0) -> +1, blanco (1) -> -1
X0 <- 1 - 2 * round(readPNG("imagenes/horse_binaria.png"))
M <- nrow(X0); N <- ncol(X0); P <- M * N
x0 <- img_a_vec(X0)

# Contaminación: Y_i = -X_i con prob. rho0, Y_i = X_i con prob. 1 - rho0
rho0 <- 0.10
set.seed(2026)
y <- contaminar_bin(x0, rho0)
Y <- vec_a_img(y, M, N)

# Verificación: número de cambios ~ Bin(P, rho0)
n_cambios <- sum(y != x0)
c(cambios = n_cambios, proporcion = n_cambios / P,
  esperado = P * rho0, de = sqrt(P * rho0 * (1 - rho0)))
table(original = x0, contaminada = y)

# Guardado: .rds (valores ±1 exactos, orden por columnas) para el MCMC; .png solo para visualizar
dir.create("datos", showWarnings = FALSE)
saveRDS(y, sprintf("datos/horse_contaminada_rho%03d.rds", round(100 * rho0)))
writePNG((1 - Y) / 2, sprintf("datos/horse_contaminada_rho%03d.png", round(100 * rho0)))

# Comparación visual
par(mfrow = c(1, 2))
mostrar_img((1 - X0) / 2, "Original")
mostrar_img((1 - Y) / 2, bquote("Contaminada (" * rho[0] == .(rho0) * ")"))

# =============================================================================
# Punto 2. MCMC: Gibbs (x, rho) + algoritmo de intercambio aproximado (beta)
# =============================================================================
pre <- ising_prep(M, N)

# Hiperparámetros (justificación en notas_informe.txt, sección 2.2)
hip <- list(a_b = 3, b_b = 4,    # beta ~ G(3, 4): mediana 0.67, IC 95% (0.16, 1.81)
            a_r = 1, b_r = 1)    # rho ~ Beta(1, 1) truncada = U(0, 1/2)
K <- 30          # barridos de Gibbs para la imagen auxiliar x*
delta <- 0.02    # desviación estándar de la propuesta de beta
n_iter <- 8000; n_burn <- 1000

# Tres cadenas con valores iniciales dispersos
set.seed(2027); x_azar <- sample(c(-1, 1), P, replace = TRUE)
cadenas <- list(
  c1 = list(beta0 = 0.20, rho0 = 0.30, x0 = y,      semilla = 101),
  c2 = list(beta0 = 0.60, rho0 = 0.10, x0 = y,      semilla = 102),
  c3 = list(beta0 = 1.20, rho0 = 0.02, x0 = x_azar, semilla = 103))
# Sensibilidad a K (una cadena por valor, más corta)
sens_K <- list(
  K10  = list(K = 10,  beta0 = 0.55, rho0 = 0.09, x0 = y, semilla = 201, n_iter = 3000, n_burn = 500),
  K100 = list(K = 100, beta0 = 0.55, rho0 = 0.09, x0 = y, semilla = 202, n_iter = 3000, n_burn = 500))

archivo <- sprintf("datos/mcmc_ising_rho%03d.rds", round(100 * rho0))
if (file.exists(archivo)) {
  res <- readRDS(archivo)            # resultados guardados: no se vuelve a correr el MCMC
} else {
  comunes <- c(list(y = y, pre = pre, delta = delta), hip)
  trabajos <- c(lapply(cadenas, c, list(K = K, n_iter = n_iter, n_burn = n_burn)), sens_K)
  res <- correr_cadenas(trabajos, comunes)
  saveRDS(res, archivo)
}
principales <- res[names(cadenas)]

# --- Diagnósticos de convergencia (después del calentamiento) ---
post <- lapply(principales, function(r) r$traza[-(1:n_burn), ])
diag_tab <- t(sapply(c("beta", "rho", "S"), function(v) {
  z <- lapply(post, function(m) m[, v])
  c(media = mean(unlist(z)), de = sd(unlist(z)),
    ESS = sum(sapply(z, ess)), Rhat = rhat(z))
}))
round(diag_tab, 4)
sapply(principales, function(r) c(aceptacion_beta = mean(r$traza[-(1:n_burn), "acepta"]),
                                  seg_por_iter = r$segundos / nrow(r$traza)))

# Sensibilidad a K
t(sapply(c(principales["c2"], res[names(sens_K)]), function(r) {
  tr <- r$traza[-(1:r$n_burn), ]
  c(beta = mean(tr[, "beta"]), rho = mean(tr[, "rho"]), aceptacion = mean(tr[, "acepta"]),
    seg_por_iter = r$segundos / nrow(r$traza))
}))

# --- Figuras de convergencia ---
col_c <- c("#1b9e77", "#d95f02", "#7570b3")
graficar_conv <- function() {
  par(mfrow = c(2, 2), mar = c(4, 4.2, 2.5, 1))
  for (v in c("beta", "rho", "S")) {
    rango <- range(sapply(principales, function(r) range(r$traza[-(1:50), v])))
    plot(NULL, xlim = c(1, n_iter), ylim = rango, xlab = "Iteración",
         ylab = switch(v, beta = expression(beta), rho = expression(rho), S = "S(x)"),
         main = paste("Traza de", switch(v, beta = "beta", rho = "rho", S = "S(x)")))
    for (k in 1:3) lines(principales[[k]]$traza[, v], col = col_c[k], lwd = 0.6)
    abline(v = n_burn, lty = 2)
  }
  legend("bottomright", legend = names(principales), col = col_c, lwd = 2, bty = "n", cex = 0.8)
  acf(post$c2[, "beta"], lag.max = 150, main = expression("ACF de " * beta * " (cadena 2)"))
}
graficar_conv()
pdf(sprintf("figuras/ising_convergencia_rho%03d.pdf", round(100 * rho0)), width = 9, height = 6.5)
graficar_conv(); dev.off()

# =============================================================================
# Punto 3. Posteriores de beta y rho, probabilidades pi_i y restauración
# =============================================================================
# Muestras posteriores: las 3 cadenas juntas, sin calentamiento (3 x 7 000 = 21 000)
beta_post <- unlist(lapply(post, function(m) m[, "beta"]))
rho_post  <- unlist(lapply(post, function(m) m[, "rho"]))
resumen_post <- function(z) c(media = mean(z), de = sd(z), mediana = median(z),
                              q2.5 = unname(quantile(z, 0.025)), q97.5 = unname(quantile(z, 0.975)))
round(rbind(beta = resumen_post(beta_post), rho = resumen_post(rho_post)), 4)
cor(beta_post, rho_post)                       # dependencia posterior entre beta y rho

# pi_i = Pr(X_i = +1 | y): promedio de las frecuencias de las 3 cadenas (igual número de iteraciones)
pi_cad <- sapply(principales, function(r) r$pi)
max(abs(pi_cad - rowMeans(pi_cad)))            # concordancia entre cadenas
pi_hat <- rowMeans(pi_cad)
PI <- vec_a_img(pi_hat, M, N)

# Restauración: estado de mayor probabilidad posterior (moda marginal por píxel)
x_hat <- ifelse(pi_hat > 0.5, 1, -1)
X_hat <- vec_a_img(x_hat, M, N)
c(empates = sum(pi_hat == 0.5),                # pi_i = 0.5 exacto (se asigna -1)
  cambiados_vs_y = sum(x_hat != y),            # píxeles que la restauración corrigió respecto a y
  inciertos = sum(pi_hat > 0.1 & pi_hat < 0.9))# píxeles con incertidumbre apreciable

# --- Figuras ---
graficar_post <- function() {
  par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 1))
  for (v in c("beta", "rho")) {
    z <- if (v == "beta") beta_post else rho_post
    hist(z, breaks = 50, freq = FALSE, col = "grey85", border = "white",
         main = paste("Posterior de", v), xlab = if (v == "beta") expression(beta) else expression(rho))
    lines(density(z), lwd = 2)
    abline(v = mean(z), lwd = 2, col = "#d95f02")
    abline(v = quantile(z, c(0.025, 0.975)), lty = 2, col = "#d95f02")
  }
}
graficar_rest <- function() {
  par(mfrow = c(1, 3), mar = c(0.5, 0.5, 2.5, 4))
  mostrar_img((1 - Y) / 2, "Contaminada")
  mostrar_img((1 - X_hat) / 2, "Restaurada")
  mostrar_mapa(PI, expression(pi[i] == Pr(X[i] == +1 ~ "|" ~ y)), zlim = c(0, 1))
}
graficar_post(); graficar_rest()
sufijo <- sprintf("rho%03d", round(100 * rho0))
pdf(sprintf("figuras/ising_posteriores_%s.pdf", sufijo), width = 9, height = 3.6); graficar_post(); dev.off()
pdf(sprintf("figuras/ising_restauracion_%s.pdf", sufijo), width = 10, height = 3.6); graficar_rest(); dev.off()
saveRDS(list(pi = pi_hat, x_hat = x_hat), sprintf("datos/ising_restaurada_%s.rds", sufijo))

# =============================================================================
# Punto 4. Comparación con la original (la original SOLO se usa para evaluar)
# =============================================================================
g <- grafo_grilla(M, N)
# Píxeles de borde en la original: algún vecino con estado distinto (franja de 1 píxel a cada lado)
borde0 <- as.vector(g$A %*% x0) != g$d * x0
evaluar <- function(xr) c(acierto = mean(xr == x0),
                          acierto_borde = mean(xr[borde0] == x0[borde0]),
                          acierto_homog = mean(xr[!borde0] == x0[!borde0]),
                          errores = sum(xr != x0))
c(pix_borde = sum(borde0), pix_homog = sum(!borde0))
round(rbind(contaminada = evaluar(y), restaurada = evaluar(x_hat)), 4)

# Tipos de error de la restauración
table(original = x0, restaurada = x_hat)
c(ruido_corregido = sum(y != x0 & x_hat == x0),    # píxeles contaminados que se recuperaron
  ruido_no_corregido = sum(y != x0 & x_hat != x0), # contaminados que siguen mal
  errores_nuevos = sum(y == x0 & x_hat != x0))     # bien observados que la restauración dañó

# Estimación de rho frente al valor de la simulación
c(rho0 = rho0, proporcion_real = mean(y != x0), media_post = mean(rho_post),
  q2.5 = unname(quantile(rho_post, 0.025)), q97.5 = unname(quantile(rho_post, 0.975)),
  Pr_rho_mayor_rho0 = mean(rho_post >= rho0))

# Influencia de beta: restauración con beta fijo (rho fijo en su media posterior).
# beta = 0 equivale a no usar dependencia espacial (x_hat = y).
betas <- c(0, 0.2, 0.3, 0.4, 0.45, 0.5, round(mean(beta_post), 3), 0.65, 0.8, 1, 1.5)
archivo_b <- sprintf("datos/ising_beta_fijo_%s.rds", sufijo)
if (file.exists(archivo_b)) {
  pi_b <- readRDS(archivo_b)
} else {
  pi_b <- sapply(seq_along(betas), function(k)
    pi_beta_fijo(y, betas[k], mean(rho_post), pre, semilla = 300 + k))
  saveRDS(pi_b, archivo_b)
}
efecto_beta <- t(apply(pi_b, 2, function(p) evaluar(ifelse(p > 0.5, 1, -1))))
round(cbind(beta = betas, efecto_beta), 4)

# Sensibilidad de la restauración a K (cadenas K10 y K100 del punto 2)
round(t(sapply(c(K10 = "K10", K30 = "c2", K100 = "K100"),
               function(k) evaluar(ifelse(res[[k]]$pi > 0.5, 1, -1)))), 4)

# --- Figuras ---
graficar_comp <- function() {
  par(mfrow = c(1, 4), mar = c(0.5, 0.5, 2.5, 0.5))
  mostrar_img((1 - X0) / 2, "Original")
  mostrar_img((1 - Y) / 2, sprintf("Contaminada (%.1f%% bien)", 100 * mean(y == x0)))
  mostrar_img((1 - X_hat) / 2, sprintf("Restaurada (%.1f%% bien)", 100 * mean(x_hat == x0)))
  # Mapa de errores: original en gris claro; rojo = negro de más, azul = negro faltante
  E <- matrix(ifelse(X0 == 1, "grey70", "white"), M, N)
  E[X_hat == 1 & X0 == -1] <- "#d7191c"; E[X_hat == -1 & X0 == 1] <- "#2c7bb6"
  plot(as.raster(E)); title(sprintf("Errores (%d)", sum(x_hat != x0)))
}
graficar_beta <- function() {
  sel <- match(c(0.3, 0.45, round(mean(beta_post), 3), 1), betas)
  layout(matrix(c(1:4, 5, 5), 1)); par(mar = c(0.5, 0.5, 2.5, 0.5))
  for (k in sel) mostrar_img(matrix((1 - ifelse(pi_b[, k] > 0.5, 1, -1)) / 2, M, N),
                             bquote(beta == .(betas[k])))
  par(mar = c(4.2, 4.2, 2.5, 1))
  matplot(betas, 100 * efecto_beta[, c("acierto_homog", "acierto_borde", "acierto")], type = "b",
          pch = 16, lty = 1, col = c("#1b9e77", "#d95f02", "black"), xlab = expression(beta),
          ylab = "% de píxeles correctos", main = "Efecto de beta (rho fijo)")
  abline(v = mean(beta_post), lty = 2); abline(v = log(1 + sqrt(2)) / 2, lty = 3, col = "grey50")
  legend("bottomright", c("Regiones homogéneas", "Bordes", "Total"),
         col = c("#1b9e77", "#d95f02", "black"), pch = 16, lty = 1, bty = "n", cex = 0.85)
}
graficar_comp(); graficar_beta()
pdf(sprintf("figuras/ising_comparacion_%s.pdf", sufijo), width = 12, height = 3.4); graficar_comp(); dev.off()
pdf(sprintf("figuras/ising_efecto_beta_%s.pdf", sufijo), width = 13, height = 3.4); graficar_beta(); dev.off()

# =============================================================================
# Punto 5. Tres niveles de contaminación: rho0 = 0.05, 0.10 y 0.20
# Mismas condiciones: semilla de contaminación, hiperparámetros, K, delta,
# iteraciones, calentamiento, valores iniciales y semillas de las cadenas.
# =============================================================================
rhos0 <- c(0.05, 0.10, 0.20)
suf <- sprintf("rho%03d", round(100 * rhos0))
ys <- lapply(rhos0, function(r0) { set.seed(2026); contaminar_bin(x0, r0) })
names(ys) <- suf
stopifnot(identical(ys$rho010, y))                 # el escenario 0.10 es el ya analizado
for (s in suf) {
  saveRDS(ys[[s]], sprintf("datos/horse_contaminada_%s.rds", s))
  writePNG((1 - vec_a_img(ys[[s]], M, N)) / 2, sprintf("datos/horse_contaminada_%s.png", s))
}

# MCMC de los escenarios que aún no se han corrido (todas sus cadenas en paralelo)
arch_s <- sprintf("datos/mcmc_ising_%s.rds", suf); names(arch_s) <- suf
faltan <- suf[!file.exists(arch_s)]
if (length(faltan) > 0) {
  trabajos <- unlist(lapply(faltan, function(s) {
    cad <- lapply(cadenas, function(cc) { if (identical(cc$x0, y)) cc$x0 <- ys[[s]]; cc })
    lapply(cad, c, list(y = ys[[s]], K = K, n_iter = n_iter, n_burn = n_burn))
  }), recursive = FALSE)
  out <- correr_cadenas(trabajos, c(list(pre = pre, delta = delta), hip))
  for (k in seq_along(faltan))
    saveRDS(setNames(out[3 * (k - 1) + 1:3], names(cadenas)), arch_s[faltan[k]])
}
esc <- lapply(suf, function(s) {
  r <- readRDS(arch_s[s])[names(cadenas)]
  pst <- lapply(r, function(m) m$traza[-(1:n_burn), ])
  pi_s <- rowMeans(sapply(r, function(m) m$pi))
  list(y = ys[[s]], res = r, post = pst, pi = pi_s, x_hat = ifelse(pi_s > 0.5, 1, -1))
})
names(esc) <- suf

# Tabla comparativa
comparacion <- t(sapply(suf, function(s) {
  e <- esc[[s]]; b <- unlist(lapply(e$post, function(m) m[, "beta"]))
  rr <- unlist(lapply(e$post, function(m) m[, "rho"]))
  c(rho0 = rhos0[match(s, suf)], prop_real = mean(e$y != x0),
    beta = mean(b), beta_q2.5 = unname(quantile(b, .025)), beta_q97.5 = unname(quantile(b, .975)),
    rho = mean(rr), rho_q2.5 = unname(quantile(rr, .025)), rho_q97.5 = unname(quantile(rr, .975)),
    Rhat_beta = rhat(lapply(e$post, function(m) m[, "beta"])),
    Rhat_rho = rhat(lapply(e$post, function(m) m[, "rho"])),
    ESS_beta = sum(sapply(e$post, function(m) ess(m[, "beta"]))),
    acept_beta = mean(sapply(e$post, function(m) mean(m[, "acepta"]))))
}))
round(comparacion, 4)
calidad <- do.call(rbind, lapply(suf, function(s) {
  e <- esc[[s]]
  rbind(contaminada = evaluar(e$y), restaurada = evaluar(e$x_hat))
}))
rownames(calidad) <- paste(rep(suf, each = 2), rownames(calidad))
round(calidad, 4)
t(sapply(esc, function(e) c(ruido_corregido = sum(e$y != x0 & e$x_hat == x0),
                            ruido_no_corregido = sum(e$y != x0 & e$x_hat != x0),
                            errores_nuevos = sum(e$y == x0 & e$x_hat != x0),
                            inciertos = sum(e$pi > 0.1 & e$pi < 0.9))))

# --- Figuras ---
graficar_escenarios <- function() {
  par(mfrow = c(3, 5), mar = c(0.5, 0.5, 2.2, 3))
  for (s in suf) {
    e <- esc[[s]]; r0 <- rhos0[match(s, suf)]
    mostrar_img((1 - X0) / 2, "Original")
    mostrar_img((1 - vec_a_img(e$y, M, N)) / 2, bquote("Contaminada, " * rho[0] == .(r0)))
    mostrar_img((1 - vec_a_img(e$x_hat, M, N)) / 2, sprintf("Restaurada (%.1f%% bien)", 100 * mean(e$x_hat == x0)))
    mostrar_mapa(vec_a_img(e$pi, M, N), expression(pi[i]), zlim = c(0, 1))
    Er <- matrix(ifelse(X0 == 1, "grey70", "white"), M, N); XH <- vec_a_img(e$x_hat, M, N)
    Er[XH == 1 & X0 == -1] <- "#d7191c"; Er[XH == -1 & X0 == 1] <- "#2c7bb6"
    plot(as.raster(Er)); title(sprintf("Errores (%d)", sum(e$x_hat != x0)))
  }
}
graficar_post_esc <- function() {
  par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 1)); col_e <- c("#1b9e77", "black", "#d95f02")
  for (v in c("beta", "rho")) {
    d <- lapply(esc, function(e) density(unlist(lapply(e$post, function(m) m[, v]))))
    plot(NULL, xlim = range(sapply(d, function(z) range(z$x))), ylim = c(0, max(sapply(d, function(z) max(z$y)))),
         xlab = if (v == "beta") expression(beta) else expression(rho), ylab = "Densidad",
         main = paste("Posterior de", v, "por nivel de ruido"))
    for (k in 1:3) lines(d[[k]], col = col_e[k], lwd = 2)
    if (v == "rho") abline(v = rhos0, col = col_e, lty = 3)
    legend("topright", legend = paste("rho0 =", rhos0), col = col_e, lwd = 2, bty = "n", cex = 0.85)
  }
}
graficar_trazas_esc <- function() {
  par(mfrow = c(2, 3), mar = c(4, 4.2, 2.5, 1))
  for (v in c("beta", "rho")) for (s in suf) {
    tr <- lapply(esc[[s]]$res, function(m) m$traza[, v])
    plot(NULL, xlim = c(1, n_iter), ylim = range(sapply(tr, function(z) range(z[-(1:50)]))),
         xlab = "Iteración", ylab = v, main = sprintf("%s, rho0 = %.2f", v, rhos0[match(s, suf)]))
    for (k in 1:3) lines(tr[[k]], col = col_c[k], lwd = 0.5)
    abline(v = n_burn, lty = 2)
  }
}
graficar_escenarios(); graficar_post_esc(); graficar_trazas_esc()
pdf("figuras/ising_escenarios.pdf", width = 13, height = 8.5); graficar_escenarios(); dev.off()
pdf("figuras/ising_posteriores_escenarios.pdf", width = 10, height = 4); graficar_post_esc(); dev.off()
pdf("figuras/ising_trazas_escenarios.pdf", width = 11, height = 6); graficar_trazas_esc(); dev.off()
