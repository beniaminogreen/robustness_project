library(tidyverse)
library(targets)

bens_bound_plot <- function(dgs, rvs) {
  rvs <- rvs %>%
    filter(method == "Iv")

  out <- df %>% 
    mutate(
      rf_rs = pmap_dbl(list(w, y, X), function(w, y, X) {
        if (!is.null(X)) {
          controls <- cbind(1, as.matrix(X))
          res <- lm.fit(x = controls, y = cbind(w, y))$residuals

          return(cor(res[, 1], res[, 2])^2)
        } else {
          return(cor(w,y)^2)
        }
      })
    )  %>%
    inner_join(rvs)

  median(out$rv / out$rf_rs)


  out %>% 
    ggplot(aes(x=rf_rs, y=rv)) + 
    geom_point() + 
    geom_abline(slope = 1, linetype = 2) + 
    coord_equal() + 
    ggtitle(
      "Robustness Value vs Reduced Form R-Squared",
      subtitle = "69 IV Analyses from Lal et al (2024)"
    ) + 
    xlab("Reduced Form R-sqared") + 
    ylab("IV Robustness Value")

  out_path = "RF_bound.svg"
  ggsave(out_path,  width = 6, height = 4)
  ggsave("RF_bound.png", width = 6, height = 4)

  return(out_path)
}

