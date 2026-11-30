###############################################################################
## 既存のジョブスクリプト一式を雛形にして、別の R スクリプト用の一式を作る
##
## なぜ:
##   pbs/04_enrich.sh は走らせる R ファイル名が中に書いてある。別のスクリプトを
##   投げるには一式を作り直す必要があるが、site.conf の読み込み・TMPDIR の
##   回避策・submit 側の資源指定を手で写すと間違える。
##   既にあるものをそのまま複製して、R ファイル名と番号だけ置き換える。
##
## 使い方:
##   Rscript make_job.R caveat_1_revised.R
##     -> pbs/05_caveat_1_revised.sh と pbs/submit_caveat_1_revised.sh ができる
##     -> 画面に出る qsub のコマンドを実行する
##
##   雛形を変えたいとき:
##   Rscript make_job.R caveat_1_revised.R 03_hosvd
##     (既定の雛形は 04_enrich)
##
## Rscript make_job.R <script.R> [雛形の番号付き名前]
###############################################################################
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("使い方: Rscript make_job.R <script.R> [雛形名]")
RS <- args[1]
TPL <- if (length(args) >= 2) args[2] else "04_enrich"

if (!file.exists(RS)) stop(sprintf("%s がありません。", RS))
if (!dir.exists("pbs")) stop("pbs/ がありません。Tamura_project で実行してください。")

tpl_job <- file.path("pbs", paste0(TPL, ".sh"))
if (!file.exists(tpl_job)) stop(sprintf("雛形 %s がありません。", tpl_job))
## submit 側の名前を探す(submit_enrich.sh のように番号が落ちていることがある)
cand <- list.files("pbs", pattern = "^submit_.*\\.sh$", full.names = TRUE)
hit <- cand[vapply(cand, function(f)
        any(grepl(TPL, readLines(f, warn = FALSE), fixed = TRUE)), TRUE)]
if (!length(hit)) stop(sprintf("%s を呼ぶ submit_*.sh が見つかりません。", TPL))
tpl_sub <- hit[1]

###############################################################################
## 新しい名前を決める
###############################################################################
stem <- sub("\\.R$", "", basename(RS))
nums <- as.integer(sub("^([0-9]+)_.*$", "\\1",
          grep("^[0-9]+_.*\\.sh$", list.files("pbs"), value = TRUE)))
nums <- nums[!is.na(nums)]
nxt  <- sprintf("%02d", if (length(nums)) max(nums) + 1L else 1L)
newb <- paste0(nxt, "_", stem)
new_job <- file.path("pbs", paste0(newb, ".sh"))
new_sub <- file.path("pbs", paste0("submit_", stem, ".sh"))

###############################################################################
## 複製して置き換える
###############################################################################
x <- readLines(tpl_job, warn = FALSE)
## R ファイルを呼んでいる行を差し替える
i <- grep("(pbs/runR\\.sh|Rscript)[[:space:]]+[^[:space:]]+\\.R", x)
if (!length(i)) stop(sprintf("%s に R を呼ぶ行が見つかりません。", tpl_job))
runner <- if (file.exists("pbs/runR.sh")) "pbs/runR.sh" else "Rscript"
## 雛形が走らせている R ファイル名を拾い、echo 行なども含めて全部置き換える
oldR <- sub(".*(?:pbs/runR\\.sh|Rscript)[[:space:]]+([^[:space:]]+\\.R).*", "\\1", x[i[1]])
if (nzchar(oldR) && oldR != x[i[1]]) x <- gsub(oldR, RS, x, fixed = TRUE)
x[i] <- sub("(pbs/runR\\.sh|Rscript)[[:space:]]+[^[:space:]]+\\.R",
            paste(runner, RS), x[i])
if (length(i) > 1) { x <- x[-i[-1]]; }   # 複数あったら最初の一行だけ残す
## 雛形の前提条件は雛形のスクリプト固有である。写すと誤った条件で止まる
## （例：00_download.R は aux/iML1515.json を作る側なのに、存在を要求してしまう）。
x <- x[!grepl("^\\[ (-s|-f|-d|true) ", x)]
## 雛形に残る失敗メッセージのスクリプト名を直す
x <- sub('echo "FAILED: [^"]*"', sprintf('echo "FAILED: %s"', RS), x)
x <- gsub(TPL, newb, x, fixed = TRUE)
## ジョブ名を個別に付ける(雛形のままだと qstat で区別できない)
jn <- substr(paste0("mnc_", stem), 1, 15)
k <- grep("^#PBS[[:space:]]+-N[[:space:]]", x)
if (length(k)) x[k] <- sprintf("#PBS -N %s", jn)
writeLines(x, new_job); Sys.chmod(new_job, "0755")

y <- readLines(tpl_sub, warn = FALSE)
y <- gsub(TPL, newb, y, fixed = TRUE)
writeLines(y, new_sub); Sys.chmod(new_sub, "0755")

###############################################################################
## 報告
###############################################################################
cat(sprintf("雛形   : %s / %s\n", tpl_job, tpl_sub))
cat(sprintf("作成   : %s\n", new_job))
cat(sprintf("         %s\n", new_sub))
cat(sprintf("走らせる: %s %s\n\n", runner, RS))
cat("--- 新しいジョブスクリプト ---\n")
cat(paste0("  ", x, collapse = "\n"), "\n")
cat("\n==================== 実行 ====================\n")
cat(sprintf("  %s\n", new_sub))
cat("\n実行中のログ:\n")
cat(sprintf("  tail -f logs/%s_latest.log\n", stem))
cat("状態:\n  qstat -u $USER\n")
