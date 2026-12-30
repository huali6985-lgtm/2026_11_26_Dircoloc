library(DirColoc)

res <- dircoloc_abf(
  beta1 = c(0.110, 0.104, 0.040),
  se1   = c(0.020, 0.020, 0.020),
  beta2 = c(-0.156, -0.150, -0.051),
  se2   = c(0.030, 0.030, 0.030),
  snp   = c("SNP1", "SNP2", "SNP3")
)

print(res)
res$summary
res$snp_results
