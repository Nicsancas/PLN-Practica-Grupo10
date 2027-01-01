library(quanteda)

dir_salida <- "resultados"
dir.create(dir_salida, showWarnings = FALSE, recursive = TRUE)

clustering <- function(corp, parecido = FALSE){
  toks <- tokens(corp, remove_punct = TRUE, remove_symbols = TRUE, remove_numbers = TRUE)
  toks <- tokens_remove(toks, pattern = stopwords('es'))
  
  dfp <- dfm_weight(dfm(toks), scheme = 'prop')
  
  distancias <- dist(as.matrix(dfp), method = 'euclidean')
  
  if (parecido) {
    m <- as.matrix(distancias)
    diag(m) <- Inf
    par <- which(m == min(m), arr.ind = TRUE)[1, ]
    
    list(clust <- hclust(distancias, method = 'ward.D2'), par <- rownames(m)[par], distancia = min(m))
  } else {
    clust = hclust(distancias, method = 'ward.D2')
  }
}

#1. Texto completo
corp <- readRDS("datos/codigo_civil.qcorpus.rds")

clust <- clustering(corp)

ruta_png <- file.path(dir_salida, "dendrograma_completo.png")
png(ruta_png, width = 1600, height = 900, res = 150)
plot(clust, main = 'Dendrograma completo',labels = FALSE)
dev.off()

#2. Texto sin derogados y dos artículos más parecidos
textos <- as.character(corp)
derogados <- grepl("^\\W*((derogado|suprimido|sin contenido)\\W*)?$", textos, ignore.case = TRUE)  
corp_sin_derogado <- corpus_subset(corp, !derogados)

lista <- clustering(corp_sin_derogado, TRUE)
clust_sin_derogado <- lista[[1]]
parecido <- lista[[2]]
distancia <- lista[[3]]

cat(sprintf("Estos dos artículos con %.4f son los más parecidos:\n- %s\n- %s\n", 
            distancia, parecido[1], parecido[2]))

ruta_png <- file.path(dir_salida, "dendrograma_sin_derogados.png")
png(ruta_png, width = 1600, height = 900, res = 150)
plot(clust_sin_derogado, main = 'Dendrograma sin derogados',labels = FALSE)
dev.off()

#3. Texto + Contexto completo
contextos <- paste(docvars(corp, "Contexto"), textos)
names(contextos) <- docnames(corp)

corp_contexto <- corpus(contextos, docvars = docvars(corp))

clust_contexto <- clustering(corp_contexto)

ruta_png <- file.path(dir_salida, "dendrograma_con_contexto_completo.png")
png(ruta_png, width = 1600, height = 900, res = 150)
plot(clust_contexto, main = 'Dendrograma con contexto completo',labels = FALSE)
dev.off()

#4. Texto + Contexto sin derogados y dos artículos más parecidos
corp_contexto_sin_derogado <- corpus_subset(corp_contexto, !derogados)

lista_contexto <- clustering(corp_contexto_sin_derogado, TRUE)
clust_contexto_sin_derogado <- lista_contexto[[1]]
parecido_contexto <- lista_contexto[[2]]
distancia_contexto <- lista_contexto[[3]]

cat(sprintf("Estos dos artículos con %.4f son los más parecidos:\n- %s\n- %s\n", 
            distancia_contexto, parecido_contexto[1], parecido_contexto[2]))

ruta_png <- file.path(dir_salida, "dendrograma_con_contexto_sin_derogados.png")
png(ruta_png, width = 1600, height = 900, res = 150)
plot(clust_contexto_sin_derogado, main = 'Dendrograma con contexto sin derogados',labels = FALSE)
dev.off()

