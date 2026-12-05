# Proyecto de Estadística Bayesiana: restauración bayesiana de imágenes

Caso de estudio de restauración de imágenes con modelos espaciales bayesianos (R).

## Estructura

| Archivo / carpeta | Contenido |
|---|---|
| `utilities.R` | Funciones comunes: grafo de la grilla, contaminación, Gibbs/MCMC Ising y RGB, diagnósticos (ESS, R-hat) |
| `punto1.R` | Actividad 1: representación de imágenes y ruido |
| `punto2.R` | Actividad 2: imagen binaria, modelo de Ising (puntos 1–5) |
| `punto4.R` | Actividad 4: imagen RGB, GMRF multivariado (puntos 0–2 y sensibilidad a la previa de λ) |
| `notas_informe.txt` | Notas y desarrollos paso a paso para el informe final |
| `imagenes/` | Imágenes originales |
| `datos/` | Imágenes contaminadas y resultados MCMC guardados (`.rds`) |
| `figuras/` | Figuras en PDF para el informe |

Los scripts cargan los resultados de `datos/*.rds` si existen, de modo que no se vuelven a correr los MCMC.
Abrir `ProyectoBayesiana.Rproj` en RStudio y ejecutar los scripts desde la carpeta del proyecto.

Pendiente: Actividad 3 (escala de grises), puntos 3–5 de la Actividad 4 y discusión.
