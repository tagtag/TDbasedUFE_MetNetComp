###############################################################################
## 図 5 と角度の検定で使う「代謝物の点」と「標的」の定義（2026-12-04）
##
## angles.R、controllability_angle.R、biplot_core.R が source() で読む。
## 同じ量を複数のスクリプトが別々に定義して食い違った（2026-12-03 に、図 5 は
## 代謝物の名前ごと、検定はイオンの組ごとに数えていた）ので、定義を一か所に置く。
##
## 定義:
##   解析は細胞質（_c）に限る（方法節 Gene-Deletion Strategies）。
##   点      iML1515 の _c の代謝物のうち、注釈されたイオンを持つもの。
##           同じイオンの組に行き着く代謝物（質量が同じ異性体など）は、測定では
##           区別できないので 1 点にまとめる。座標はイオンの負荷量の平均。
##   標的    解析に使う戦略（_c、全遺伝子が測定済み、5 遺伝子以上）の標的を含む点。
##   除外    MetNetComp の _c の標的だが、戦略が絞り込みですべて落ちた代謝物を含む点。
##           標的とも非標的とも言えない。
##   非標的  それ以外の点。
##   共通方向は、標的が点を持つ戦略だけから求める（match_strategies）。
##
## 使い方:
##   source("met_points.R")
##   PT <- build_points(met2kegg, kegg2ion, u2, u3, used_targets, db_targets, ion2kegg)
##   inP <- match_strategies(U$target_id, PT)
###############################################################################
suppressPackageStartupMessages(library(data.table))

build_points <- function(met2kegg, kegg2ion, u2, u3, used_targets, db_targets,
                         ion2kegg = NULL) {
  deg_ <- function(y, x) { a <- atan2(y, x)*180/pi; ifelse(a < 0, a + 360, a) }
  mets <- names(met2kegg)[grepl("_c$", names(met2kegg))]
  mion <- lapply(mets, function(m) { cs <- met2kegg[[m]]
    sort(unique(unlist(kegg2ion[cs[cs %in% names(kegg2ion)]]))) })
  ok <- lengths(mion) >= 1L
  mets <- mets[ok]; mion <- mion[ok]
  ## 行の順序を変える操作（merge など）より前に、イオンの組と座標を同じ行に持たせる。
  ## 注意: data.table() の key= は予約引数なので、列名は ion_key にする。
  M <- data.table(met = mets,
                  ion_key = vapply(mion, function(ii) paste(ii, collapse = ","), ""),
                  n_ion = as.double(lengths(mion)),
                  w2 = vapply(mion, function(ii) mean(u2[ii], na.rm = TRUE), 0),
                  w3 = vapply(mion, function(ii) mean(u3[ii], na.rm = TRUE), 0),
                  n_cand = if (is.null(ion2kegg)) NA_real_ else
                    vapply(mion, function(ii) median(lengths(ion2kegg[as.character(ii)])), 0),
                  used = mets %in% used_targets,
                  indb = mets %in% db_targets)
  PT <- M[order(-used, met), .(met = met[1], mets = paste(sort(met), collapse = " "),
                               n_ion = n_ion[1], w2 = w2[1], w3 = w3[1], n_cand = n_cand[1],
                               used = any(used), indb = any(indb)), by = ion_key]
  PT[, angle := deg_(w3, w2)]
  PT[, r := sqrt(w2^2 + w3^2)]
  PT[, status := ifelse(used, "target", ifelse(indb, "dropped", "nontarget"))]
  ## 点にまとめる前の、代謝物ごとの表も残す（検定の「畳む前」との比較に使う）
  M[, angle := deg_(w3, w2)]
  M[, r := sqrt(w2^2 + w3^2)]
  M[, status := PT$status[match(ion_key, PT$ion_key)]]
  setattr(PT, "per_met", M)
  cat(sprintf("代謝物の点: _c の代謝物 %d -> 点 %d（標的 %d / 非標的 %d / 除外 %d）\n",
              nrow(M), nrow(PT), sum(PT$status == "target"),
              sum(PT$status == "nontarget"), sum(PT$status == "dropped")))
  PT
}

## 戦略のうち、標的が点を持つもの（共通方向を求める戦略）
match_strategies <- function(target_ids, PT) {
  tmets <- unlist(strsplit(PT[status == "target", mets], " "))
  target_ids %in% tmets
}

## 戦略の標的が属する点の角度（点を持たなければ NA）
point_angle <- function(target_ids, PT) {
  m <- PT[, .(met1 = unlist(strsplit(mets, " "))), by = .(ion_key, angle)]
  m$angle[match(target_ids, m$met1)]
}
