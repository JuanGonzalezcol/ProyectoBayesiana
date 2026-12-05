source("utilities.R")

# Lectura: readPNG devuelve intensidades en [0, 1]
X_bin <- 1 - 2 * round(readPNG("imagenes/horse_binaria.png"))   # negro (0) -> +1, blanco (1) -> -1
X_gri <- readPNG("imagenes/camera_grises.png")
X_rgb <- readPNG("imagenes/astronaut_rgb.png")[, , 1:3]
M <- nrow(X_gri); N <- ncol(X_gri)

# Grafo y verificación de grados
g <- grafo_grilla(M, N)
G <- vec_a_img(g$d, M, N)
table(G[c(1, M), c(1, N)])                                # esquinas: 2
table(c(G[c(1, M), 2:(N - 1)], G[2:(M - 1), c(1, N)]))    # bordes: 3
table(G[2:(M - 1), 2:(N - 1)])                            # interiores: 4

# Vectorización y reconstrucción
Xm <- rgb_a_mat(X_rgb)                                    # fila i = (R_i, G_i, B_i)
stopifnot(all(vec_a_img(img_a_vec(X_gri), M, N) == X_gri),
          all(mat_a_rgb(Xm, M, N) == X_rgb))

# Visualización
par(mfrow = c(1, 3))
mostrar_img((1 - X_bin) / 2, "Binaria")
mostrar_img(X_gri, "Escala de grises")
mostrar_img(X_rgb, "RGB")

# Exploración
table(X_bin)
summary(as.vector(X_gri))
summary(Xm)
cor(Xm)
par(mfrow = c(1, 3))
barplot(table(X_bin), names.arg = c("-1 (blanco)", "+1 (negro)"), main = "Binaria")
hist(X_gri, breaks = 50, main = "Escala de grises", xlab = "Intensidad")
plot(density(Xm[, "R"]), col = "red", ylim = c(0, 2.5), main = "RGB", xlab = "Intensidad")
lines(density(Xm[, "G"]), col = "green4")
lines(density(Xm[, "B"]), col = "blue")

