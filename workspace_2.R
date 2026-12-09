library(tidyverse)
library(targets)


df <- tar_read(sims)

partial_r <- function(r_ab, r_ac, r_bc) {
  (r_ab - r_ac * r_bc) / sqrt((1 - r_ac^2) * (1 - r_bc^2))
}

unpartial_r <- function(r_ab_c, r_ac, r_bc) {
  r_ac * r_bc + r_ab_c * sqrt((1 - r_ac^2) * (1 - r_bc^2))
}

df <- df |>
  dplyr::mutate(
    r_uz    = unpartial_r(rho_2, rho_1, r_zw),
    r_uw_z  = partial_r(rho_1, r_uz, r_zw),
    r_yu_z  = unpartial_r(rho_3, p_yw_z, r_uw_z),
    r2_iv_exogeneity = rho_1^2,                               # W ~ U
    r2_iv_exclusion  = partial_r(p_yw_z, r_yu_z, r_uw_z)^2,  # Y ~ W | Z, U
    r2_soo_treatment = rho_2^2,                               # Z ~ U | W
    r2_soo_outcome   = rho_3^2                                # Y ~ U | Z, W
  ) |>
  dplyr::select(-r_uz, -r_uw_z, -r_yu_z)

df %>% 
  filter(method == "Soo") %>%
  ggplot(aes(x=r2_soo_treatment, y=r2_soo_outcome)) + 
  geom_point() + 
  theme_minimal() + 
  ggtitle(
    "Violations of Both SOO Assumptions at rho Selected by Optimization"
  ) + 
  xlab("Treatment Confounding Violation") + 
  ylab("Outcome Confounding Violation")

df %>% 
  filter(method == "Iv") %>%
  ggplot(aes(x=r2_iv_exogeneity, y=r2_iv_exclusion)) + 
  geom_point() + 
  theme_minimal() + 
  ggtitle(
    "Violations of Both IV Assumptions at rho Selected by Optimization"
  ) + 
  xlab("Exogeneity Violation") + 
  ylab("Exclusion Restriction  Violation")



#
# # # Across what percentage of DGP's does SOO dominate? 
# # data %>% 
# #   select(r_yz,r_zw,p_yw_z, method, rv) %>% 
# #   pivot_wider(names_from = method, values_from = rv)  %>% 
# #   summarize(
# #     soo_more_robust = mean(Soo>Iv),
# #     soo_more_robust_than_exog = mean(Soo>ExogenousIV),
# #     soo_more_robust_than_excludable = mean(Soo>ExcludableIV)
# #   )
#
#
# # data %>% 
# #   select(r_yz,r_zw,p_yw_z, method, rv) %>% 
# #   pivot_wider(names_from = method, values_from = rv)   %>% 
#
#
#
#
# #  Relationship between IV RV and First-Stage R-Squared
# data %>% 
#   filter(method == "Iv")  %>% 
#   ggplot(aes(x=r2_wy, y = rv)) +
#   geom_abline(slope = 1, linetype = 2) + 
#   geom_point() + 
#   theme_bw()  + 
#   ggtitle(
#     "IV-RV by First-Stage R-Squared",
#   )  +
#   xlab("Reduced-Form R-Squared") + 
#   ylab("Robustness Value") 
#
# data %>% 
#   filter(method == "ExogenousIV")  %>% 
#   ggplot(aes(x=r2_wy, y = rv)) +
#   geom_abline(slope =1 ) + 
#   geom_point(alpha =.4) + 
#   theme_bw()  + 
#   ggtitle(
#     "IV-RV by First-Stage R-Squared",
#     "Imposing Exogeneity"
#   )  +
#   xlab("First-Stage R-Squared") + 
#   ylab("Robustness Value, Imposing Exogeneity of Instrument")
#
# data %>% 
#   filter(method == "ExcludableIV")  %>% 
#   ggplot(aes(x=r2_wy, y = rv)) +
#   geom_abline(slope =1 ) + 
#   geom_point() + 
#   theme_bw()  + 
#   ggtitle(
#     "IV-RV by First-Stage R-Squared",
#     "Imposing Exclusion Restriction"
#   )   +
#   xlab("First-Stage R-Squared") + 
#   ylab("Robustness Value, Imposing Exclusion Restriction")
