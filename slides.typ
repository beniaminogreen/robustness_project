#import "@preview/diatypst:0.9.3": *

#show: slides.with(
  title: "IV Project Progress", 
  subtitle: "",
  date: "Nov 11, 2026",
  authors: ("Ben Green"),
)

#let betaw = text(fill: purple)[$beta_w_z$]
#let excr = text(fill: purple)[$R_(Y ~ W | Z, U)$] 
#let excr2 = text(fill: purple)[$R^2_(Y ~ W | Z, U)$] 
#let exogr = text(fill: purple)[$R_(W ~ U)$] 
#let exogr2 = text(fill: purple)[$R^2_(W ~ U)$] 
#let betau = text(fill: blue)[$beta_u$]
#let phiu = text(fill: purple)[$phi_u$]

= Progress

== Progress

1. Created Contour Plots For IV
2. Derived Algebraic Bound for RV_IV under exclusion restriction


*To Do:* 

1. Add rectangle to original bias plots (Cory's suggestion)
2. Deliver typed report (by Friday)


== Contour Plots for IV: 

More complicated than contour plots for SOO bias, because bias is a function of 3 parameters: 

$
"bias"(tau_("IV")) =  underbrace(frac(1, R_(Z ~ W)) frac("sd"(W), "sd"(Z)), "Observable Scaling Factor"){
  underbrace(betaw, "Exclusion Restriction")  + betau underbrace(phiu, "Exogeneity") frac("Var"(U), "Var"(W))
}
$

So for each point determined by $betaw$ $phiu$, we will have multiple possible values of the bias. 
  - Worse, $betaw$ is a non-linear function of our $rho$ parameters

As a provisional step, I solve this using a grid search: 

1. Draw $10^6$ values of $rho in [0,1]^3$
2. Find the maximum absolute bias for each value of $betaw$, $phiu$  

== Simulated Example 1: 

#figure(
  image("figures/simulated_iv_contour/good_example.png")
)

== Simulated Example 2: 

#figure(
  image("figures/simulated_iv_contour/1.png")
)

== Simulated Example 3: 

#figure(
  image("figures/simulated_iv_contour/2.svg")
)

== Simulated Example 4: 

#figure(
  image("figures/simulated_iv_contour/3.svg")
)


== Real Examples: 

#figure(
  image("figures/iv_contour/Acharya (2016).png")
)

#figure(
  image("figures/iv_contour/Alt (2015).png")
)

#figure(
  image("figures/iv_contour/Dietrich (2015).png")
)


#figure(
  image("figures/iv_contour/Johns (2016).png")
)


#figure(
  image("figures/iv_contour/Lei (2022).png")
)


#figure(
  image("figures/iv_contour/Henderson (2016)_a.png")
)



