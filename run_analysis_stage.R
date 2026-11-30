## run_all.R の analysis 段階を呼ぶだけのラッパ。
## make_job.R は引数付きのコマンドを扱えないので、引数なしのスクリプトにしてある。
st <- system2("Rscript", c("run_all.R", "analysis"))
quit(save = "no", status = st)
