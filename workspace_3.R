library(tidyverse)
library(targets)
library(ivrobustness)
library(ggforce)
library(ggcorrplot)
library(patchwork)

tar_source()

for (i in seq(100)) {
  params <- round(runif(3,-1,1),3)

  ds <- make_dataset(params[1], params[2], params[3])   %>% 
    as.matrix()

  ds[,1] <- ds[,1] - mean(ds[,1])
  ds[,2] <- ds[,2] - mean(ds[,2])
  ds[,3] <- ds[,3] - mean(ds[,3])
  cmat <- ivrobustness:::CovarianceMatrix$new(
    as.numeric(ds[,1]), 
    as.numeric(ds[,2]), 
    as.numeric(ds[,3])
  )

  corrplot <- make_corr_plot(
    as.numeric(ds[,1]), 
    as.numeric(ds[,2]), 
    as.numeric(ds[,3])
  )

  bens_bound <- cov(ds[,2], ds[,3])^2
  out_df <- robustness_values(ds[,1], ds[,2], ds[,3])
  rv <- out_df$rv[2]
  iv_est <- cmat$iv_estimate()
  n <- 1*10^6
  rhos <- tibble(
    rho_1 = runif(n, -1,1),
    rho_2 = runif(n, -sqrt(0.95), sqrt(0.95)),
    rho_3 = runif(n,-1,1)
  )  %>% 
    mutate(
      tau = pmap_dbl(list(rho_1, rho_2, rho_3), function(x,y,z) {
        cmat$extend(c(x,y,z))$tau()
      }), 
      iv_y = pmap_dbl(list(rho_1, rho_2, rho_3), function(x,y,z) {
        cmat$extend(c(x,y,z))$iv_y()
      }), 
      iv_z = pmap_dbl(list(rho_1, rho_2, rho_3), function(x,y,z) {
        cmat$extend(c(x,y,z))$iv_z()
      }), 
    )
  n_bins <- 50
  edges <- seq(-1, 1, length.out = n_bins+1)

  contour_plot <- rhos  %>% 
    mutate(
      iv_y_bin = cut(iv_y, breaks = edges, include.lowest = TRUE, labels = FALSE),
      iv_z_bin = cut(iv_z, breaks = edges, include.lowest = TRUE, labels = FALSE),
      abs_bias = abs(iv_est - tau) / abs(iv_est),
    ) %>% 
    summarize(
      abs_bias = max(abs_bias),
      .by = c(iv_y_bin, iv_z_bin)
    )  %>% 
    mutate(
      iv_y = edges[iv_y_bin],
      iv_z = edges[iv_z_bin]
    )  %>% 
    ggplot(aes(x = iv_y, y = iv_z, fill = abs_bias)) + 
    geom_raster()  + 
    geom_contour(aes(z = abs_bias), breaks = 1, linetype = 2, col = "red") + 
    scale_fill_gradient(low = "white", high = "steelblue") +
    theme_minimal() + 
    labs(
      fill = "Absolute\nRelative Bias"
    ) + 
    xlab(" Partial Correlation of Y and W | ZU") + 
    ylab("Correlation of W and U") + 
    ggtitle(
      str_glue("Contour Plots For IV"),
      subtitle = str_glue("Rho = ({params[1]}, {params[2]}, {params[3]})")
    ) 

  contour_plot + corrplot

  ggsave(str_glue("figures/simulated_iv_contour/{i}.svg"), width = 14)
}

