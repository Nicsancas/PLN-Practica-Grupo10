library(quanteda)
library(quanteda.textstats)

set.seed(123)

ruta_corpus <- "datos/codigo_civil.qcorpus.rds"
dir_resultados <- "resultados"
dir.create(dir_resultados, showWarnings = FALSE, recursive = TRUE)

corp <- readRDS(ruta_corpus)
textos_doc <- as.character(corp)
ctx_doc <- as.character(docvars(corp, "Contexto"))
nombres_doc <- docnames(corp)

# Aplanar Contexto a una sola linea para concatenar sin alterar el corpus base
ctx_linea <- gsub("\\s+", " ", trimws(gsub("[\r\n]+", " | ", ctx_doc)))
textos_ctx_doc <- paste(ctx_linea, textos_doc, sep = " - ")

construir_dfm <- function(textos, nombres) {
  corp_tmp <- corpus(textos, docnames = nombres)
  toks <- tokens(
    corp_tmp,
    remove_punct = TRUE,
    remove_numbers = TRUE,
    remove_symbols = TRUE
  )
  toks <- tokens_tolower(toks)
  toks <- tokens_remove(toks, stopwords("es"))
  dfm(toks)
}

calcular_clustering <- function(textos, nombres, excluir_derogados = FALSE, textos_ref = NULL) {
  idx_keep <- seq_along(textos)
  
  if (excluir_derogados) {
    if (is.null(textos_ref)) {
      textos_ref <- textos
    }
    es_baja <- grepl("^\\s*\\((Derogado|Suprimido)\\)\\s*$", textos_ref, ignore.case = TRUE)
    idx_keep <- which(!es_baja)
  }
  
  textos_sub <- textos[idx_keep]
  nombres_sub <- nombres[idx_keep]
  
  dfm_obj <- construir_dfm(textos_sub, nombres_sub)
  mat <- as.matrix(dfm_weight(dfm_obj, scheme = "prop"))
  d_mat <- dist(mat, method = "euclidean")
  
  m <- as.matrix(d_mat)
  diag(m) <- Inf
  
  # Par con distancia minima absoluta (puede ser 0 por empates o derogados)
  pos_min <- which(m == min(m), arr.ind = TRUE)[1, ]
  i_min <- pos_min[1]
  j_min <- pos_min[2]
  
  # Primer par con distancia estrictamente positiva para analisis sustantivo
  m_pos <- m
  m_pos[m_pos <= 1e-12] <- Inf
  if (all(is.infinite(m_pos))) {
    doc_pos_a <- NA_character_
    doc_pos_b <- NA_character_
    dist_pos <- NA_real_
  } else {
    pos_p <- which(m_pos == min(m_pos), arr.ind = TRUE)[1, ]
    i_p <- pos_p[1]
    j_p <- pos_p[2]
    doc_pos_a <- rownames(m)[i_p]
    doc_pos_b <- rownames(m)[j_p]
    dist_pos <- m[i_p, j_p]
  }
  
  list(
    hc = hclust(d_mat, method = "ward.D2"),
    doc_a = rownames(m)[i_min],
    doc_b = rownames(m)[j_min],
    distancia = m[i_min, j_min],
    doc_pos_a = doc_pos_a,
    doc_pos_b = doc_pos_b,
    distancia_positiva = dist_pos,
    n_docs = nrow(m)
  )
}

guardar_dendrograma <- function(hc_obj, ruta_png, titulo) {
  png(ruta_png, width = 1600, height = 900, res = 150)
  plot(hc_obj, labels = FALSE, main = titulo, xlab = "", sub = "")
  dev.off()
}

# 1) Solo documentos
res_doc <- calcular_clustering(
  textos = textos_doc,
  nombres = nombres_doc,
  excluir_derogados = FALSE
)
res_doc_sin_der <- calcular_clustering(
  textos = textos_doc,
  nombres = nombres_doc,
  excluir_derogados = TRUE,
  textos_ref = textos_doc
)

# 2) Contexto + documento concatenado (filtrando por el mismo criterio sobre textos_doc)
res_ctx <- calcular_clustering(
  textos = textos_ctx_doc,
  nombres = nombres_doc,
  excluir_derogados = FALSE
)
res_ctx_sin_der <- calcular_clustering(
  textos = textos_ctx_doc,
  nombres = nombres_doc,
  excluir_derogados = TRUE,
  textos_ref = textos_doc
)

# Guardar los 4 dendrogramas
guardar_dendrograma(
  res_doc$hc,
  file.path(dir_resultados, "dendrograma_solo_documentos.png"),
  "Dendrograma Codigo Civil (solo documentos)"
)
guardar_dendrograma(
  res_ctx$hc,
  file.path(dir_resultados, "dendrograma_contexto_documento.png"),
  "Dendrograma Codigo Civil (contexto + documento)"
)
guardar_dendrograma(
  res_doc_sin_der$hc,
  file.path(dir_resultados, "dendrograma_solo_documentos_sin_derogados.png"),
  "Dendrograma Codigo Civil (solo documentos, sin derogados/suprimidos)"
)
guardar_dendrograma(
  res_ctx_sin_der$hc,
  file.path(dir_resultados, "dendrograma_contexto_documento_sin_derogados.png"),
  "Dendrograma Codigo Civil (contexto + documento, sin derogados/suprimidos)"
)

# Imprimir resumen para la memoria
cat("Solo documentos (todos, n =", res_doc$n_docs, "):",
    res_doc$doc_a, "||", res_doc$doc_b, "dist =", res_doc$distancia,
    "| pos:", res_doc$doc_pos_a, "||", res_doc$doc_pos_b, "dist_pos =", res_doc$distancia_positiva, "\n")
cat("Solo documentos (sin derogados/suprimidos, n =", res_doc_sin_der$n_docs, "):",
    res_doc_sin_der$doc_a, "||", res_doc_sin_der$doc_b, "dist =", res_doc_sin_der$distancia,
    "| pos:", res_doc_sin_der$doc_pos_a, "||", res_doc_sin_der$doc_pos_b, "dist_pos =", res_doc_sin_der$distancia_positiva, "\n")
cat("Contexto + documento (todos, n =", res_ctx$n_docs, "):",
    res_ctx$doc_a, "||", res_ctx$doc_b, "dist =", res_ctx$distancia,
    "| pos:", res_ctx$doc_pos_a, "||", res_ctx$doc_pos_b, "dist_pos =", res_ctx$distancia_positiva, "\n")
cat("Contexto + documento (sin derogados/suprimidos, n =", res_ctx_sin_der$n_docs, "):",
    res_ctx_sin_der$doc_a, "||", res_ctx_sin_der$doc_b, "dist =", res_ctx_sin_der$distancia,
    "| pos:", res_ctx_sin_der$doc_pos_a, "||", res_ctx_sin_der$doc_pos_b, "dist_pos =", res_ctx_sin_der$distancia_positiva, "\n")

saveRDS(
  list(
    solo_documentos = res_doc,
    solo_documentos_sin_derogados = res_doc_sin_der,
    contexto_documento = res_ctx,
    contexto_documento_sin_derogados = res_ctx_sin_der
  ),
  file = file.path(dir_resultados, "resumen_dendrogramas.rds")
)
