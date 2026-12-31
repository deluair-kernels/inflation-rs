args <- as.integer(commandArgs(trailingOnly = TRUE))
n <- args[1]
m <- args[2]
x <- readBin("target/input.bin", double(), 3*n + m)
f <- x[seq_len(n)]
root <- sqrt(x[n + seq_len(n)])
df <- x[2*n + seq_len(n)]
scaled <- log(f)/root
sigmas <- x[3*n + seq_len(m)]
price <- function() {
    vapply(sigmas, function(s) {
        z <- s*root
        d <- -scaled/s - z/2
        df*pmax(pnorm(d+z) - f*pnorm(d), 0)
    }, numeric(n))
}
for (i in 1:11) {
    start <- proc.time()[["elapsed"]]
    res <- price()
    cat((proc.time()[["elapsed"]] - start)*1e9, "\n")
}
writeBin(res, "target/R.bin")
