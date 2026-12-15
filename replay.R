# Regenerate Supplementary Table S3 of Chen et al. 2025 in base R, without Python.
#
# The paper says "Statistical analyses were performed using R (v4.1.3) and GraphPad Prism 9.0".
# The values themselves come from NumPy's legacy generator, np.random.seed(12345). R can
# reproduce that stream only by imitating NumPy step by step:
#   1. NumPy seeds the Mersenne Twister with init_genrand(12345); R's set.seed() scrambles the
#      seed first. The script computes init_genrand(12345) and loads it into .Random.seed, so
#      runif() then returns NumPy's raw 32-bit outputs divided by 2^32.
#   2. random_sample() / uniform(): one 53-bit double from two 32-bit outputs (u53 below).
#   3. normal(): NumPy's polar Box-Muller with one cached value (gauss below).
#   4. randint(lo, hi): one 32-bit output per try, masked to the next power of two minus one,
#      rejected while above hi - lo - 1.
#
# Run:  Rscript replay.R     (exits non-zero if any cell fails to reproduce)

d <- read.csv("table_s3_alpha_per_sample.csv", colClasses = "character")

# --- 1. NumPy's MT19937 state for seed 12345, loaded into R ---------------------------------
mul32 <- function(a, x) {          # (a * x) mod 2^32 in exact double arithmetic
  ah <- a %/% 65536; al <- a %% 65536
  ((al * x) %% 2^32 + ((ah * x) %% 65536) * 65536) %% 2^32
}
init_genrand <- function(s) {
  mt <- numeric(624); mt[1] <- s
  for (i in 2:624) {
    x <- mt[i - 1]
    x <- x - x %% 4 + bitwXor(as.integer(x %% 4), as.integer(x %/% 2^30))   # x ^ (x >> 30)
    mt[i] <- (mul32(1812433253, x) + (i - 1)) %% 2^32
  }
  mt
}
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(1)                                   # creates .Random.seed with the right kind code
mt <- init_genrand(12345)
.Random.seed <- c(.Random.seed[1], 624L, as.integer(ifelse(mt >= 2^31, mt - 2^32, mt)))

# --- 2-4. NumPy's uniform, normal and randint -----------------------------------------------
next32 <- function() round(runif(1) * 2^32)                  # one raw 32-bit output
u53 <- function() (next32() %/% 32 * 67108864 + next32() %/% 64) / 9007199254740992
cache <- NULL
gauss <- function() {
  if (!is.null(cache)) { g <- cache; cache <<- NULL; return(g) }
  repeat {
    x1 <- 2 * u53() - 1; x2 <- 2 * u53() - 1
    r2 <- x1 * x1 + x2 * x2
    if (r2 < 1 && r2 != 0) break
  }
  f <- sqrt(-2 * log(r2) / r2)
  cache <<- f * x1
  f * x2
}
np_normal <- function(mean, sd, n) vapply(seq_len(n), function(i) mean + sd * gauss(), 0)
np_uniform <- function(lo, hi, n) vapply(seq_len(n), function(i) lo + (hi - lo) * u53(), 0)
np_randint <- function(lo, hi, n) {
  rng <- hi - lo - 1
  mask <- 2^ceiling(log2(rng + 1)) - 1
  vapply(seq_len(n), function(i) { repeat { v <- next32() %% (mask + 1); if (v <= rng) return(lo + v) } }, 0)
}

# --- the generating program (same order as replay.py) ---------------------------------------
shannon_ics <- np_normal(3.0, 0.25, 40);  shannon_no <- np_normal(3.6, 0.25, 13)
simpson_ics <- pmin(1 - np_uniform(0, 0.2, 40), 0.95)
simpson_no  <- pmin(1 - np_uniform(0, 0.12, 13), 0.98)
pielou_ics  <- pmin(shannon_ics / log(20), 0.95)
pielou_no   <- pmin(shannon_no / log(25), 0.98)
observed_ics <- np_randint(30, 50, 40);   observed_no <- np_randint(45, 65, 13)
chao1_ics <- observed_ics + np_randint(5, 15, 40)
chao1_no  <- observed_no + np_randint(2, 10, 13)
fev1_ics <- np_normal(54, 8, 40);         fev1_no <- np_normal(62, 7, 13)
cat_ics  <- np_normal(16, 4, 40);         cat_no  <- np_normal(12, 3, 13)

gen <- list(Shannon = c(shannon_ics, shannon_no), Simpson = c(simpson_ics, simpson_no),
            Pielou = c(pielou_ics, pielou_no), Observed = c(observed_ics, observed_no),
            Chao1 = c(chao1_ics, chao1_no), FEV1_percent = c(fev1_ics, fev1_no),
            CAT = c(cat_ics, cat_no))

# --- compare: the generated double, printed with 17 significant digits, must equal the -----
# --- published number printed the same way (no parsing tolerance) ---------------------------
ok <- 0; tot <- 0
for (col in names(gen)) {
  pub <- sprintf("%.17g", as.numeric(d[[col]]))
  g <- sprintf("%.17g", gen[[col]])
  k <- sum(pub == g)
  cat(sprintf("%-13s %2d of %d cells reproduced exactly\n", col, k, nrow(d)))
  ok <- ok + k; tot <- tot + nrow(d)
}
cat(sprintf("\n%d of %d numeric cells of Table S3 reproduced exactly in R (NumPy's seed-12345 stream, rebuilt by hand).\n",
            ok, tot))
quit(status = if (ok == tot) 0 else 1)
