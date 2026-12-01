rm(list = ls(all = TRUE)) # Erase from R environment all variables created previously

library(sfcr)
library(tidyverse)
library(RColorBrewer)
library(plotly)
library(ggthemes)
library(here)

# Introduction####

  #Code by Louison Cahen-Fourot (lcahenfo@ruc.dk) from Lagoarde-Ségot, T. (2025). Introduction to Ecological Macroeconomic Modeling. In T. Lagoarde-Ségot (Ed.), Ecological Economics and Finance: An Introduction to Sustainable Monetary and Financial Systems (pp. 63–72). Springer Nature Switzerland. https://doi.org/10.1007/978-3-031-71249-4_7

  #This code is primarily for pedagogical purpose to train students in ecological stock-flow consistent modelling.

  #This code uses the package SFCR from João Macalos (https://github.com/joaomacalos/sfcr) 

  # Note: SFCR is simple to use and specifically designed for SFC models. It already allows to do a lot of things. Yet, there isn't only one R package you can use. For instance, our colleagues at Aalborg University use the BIMETS package for the SFC model of Denmark they develop. BIMETS is a more generalist package and has more possibilities than SFCR. You can check it here: https://cran.r-project.org/web/packages/bimets/index.html and https://cran.r-project.org/web/packages/bimets/vignettes/bimets.pdf.

# Step 1: Write the equations accounting and behavioral equations####

  simE_eqs <- sfcr_set(
    #**** Economic equations****
    T_s ~ T_d,
    Yd ~ WB - T_s,
    WB ~ W * N_s,
    C_d ~ alpha_1 * Yd + alpha_2 * H_h[-1] - d_t,
    H_h ~ Yd - C_d + H_h[-1],
    N_s ~ N_d,
    N_d ~ Y / W,
    C_s ~ C_d,
    G_s ~ G_d,
    Y ~ C_s + G_s,
    T_d ~ theta * W * N_s,
    H_s ~ G_d - T_d + H_s[-1], # This is the cash money issued by government to finance its expenditures beyond taxes, i.e., public debt
    V_h ~ H_h, # creating a net worth variable for households to have a consistent balance sheet
    V_g ~ H_s, # creating a net worth variable for government to have a consistent balance sheet
    S ~ Yd - C_d, # annual savings (= change in money stocks H_s - H_s[-1])
    D ~ T_d - G_d, # public deficit (presented as taxes minus expenditures so a negative number means deficit [Lagoarde-Ségot presents it the other way around])
    #**** Energy and climate equations****
    E ~ eps * Y,
    E_f ~ (1 - mu) * E,
    E_r ~ mu * E,
    EMIS ~ omega * E_f,
    CO2_cum ~ CO2_cum[-1] + EMIS,
    T_at ~ T_at[-1] + tho * EMIS,
    d_t ~ exp(T_at - T_at0)
  )

# Step 2: Write the parameters and assign them values ; do the same with the endogenous variables requiring an initial value####

  # Tip for parameters values: Lagoarde-Ségot (2025) chapter only indicates the parameter value for mu. For the other parameters, values are as follows: eps = 7.65 ; omega = 0.15 ; tho = 0.000864 ; T_at0 = 13
  # Tip for initial values of variables: T_at = 13 ; d_t = 1

  simE_param <- sfcr_set(
    #*** Economic parameters***
    G_d ~ 20,
    W ~ 1,
    alpha_1 ~ 0.6,
    alpha_2 ~ 0.4,
    theta ~ 0.2,
    #*** Energy and climate parameters***
    eps ~ 7.65, # energy intensity of GDP
    mu ~ 0.05, # share of renewables in energy mix
    omega ~ 0.15, # CO2 intensity of fossil energy consumption
    tho ~ 0.000864, # Temperature coefficient of CO2 emissions
    T_at0 ~ 13, # temperature that would have been observed in the absence of industrial carbon emissions since the simulation began
  )
  
  simE_initial <- sfcr_set(
    T_at ~ 13, # Initial value for the temperature
    d_t ~ 1
  )

# Step 3: Stocks and flow matrices and stock-flow consistency check####
  
# Write down the sectors in columns and flows and stocks in rows

  tfm_simE <- sfcr_matrix(
    columns = c("Households", "Firms", "Government"),
    codes = c("h", "f", "g"),
    c("Consumption", h = "-C_d", f = "+C_s"),
    c("Govt. exp.", f = "+G_s", g = "-G_d"),
    c("Factor income", h = "+W*N_s", f = "-W*N_s"),
    c("Taxes", h = "-T_s", g = "+T_d"),
    c("Variation in money supply", h = "-d(H_h)", g = "+d(H_s)")
  )
  
  bsm_simE <- sfcr_matrix(
    columns = c("Households", "Firms", "Government"),
    codes = c("h", "f", "g"),
    c("Money", h = "+H_h", f = "0", g = "-H_s"),
    c("Net Worth", h = "-V_h", f = "0", g = "+V_g")
  )
  
  sfcr_matrix_display(tfm_simE, "tfm")
  sfcr_matrix_display(bsm_simE, "bs")

# Step 4: Run baseline scenario####

  # Here you should also define the hidden stock-flow consistency check equation using the argument "hidden" in function sfcr_baseline()

  simE <- sfcr_baseline(
    equations = simE_eqs,
    external = simE_param,
    initial = simE_initial,
    periods = 44, # adjust the number of periods
    hidden = c("H_h" = "H_s"), # specify hidden equation
    method = "Broyden" # choose solver
  )

# Step 5: Validation of the stock-flow consistency####

  # On top of using the function sfcr_validate(), you can also check the stock-flow consistency of the model using the hidden equation with the function all.equal(). If your model is stock-flow consistent, the function will yield TRUE.

  sfcr_validate(tfm_simE, simE, which = "tfm")
  sfcr_validate(bsm_simE, simE, which = "bs")
  all.equal(simE$H_h, simE$H_s) # Additional stock-flow consistency check using the hidden equation. If TRUE then the model is SFC.

# Step 6: Check your results####

  # compare them to Lagoarde-Ségot (2025, figure 7.3)

# Step 7: Visualize baseline results####

# Using the simE dataframe, generate a dataframe in the long format storing the results of the baseline simulation and use this dataframe to generate a ggplot2 figure of the results over the n periods simulation
# Don't be surprised if the value of some variable such as public deficit at period 1 is different from their value in Lagoarde-Ségot. This is because R initializes the model in period 1 where all variables have a value of 0, except those for which you set an initial value. This initialisation is done in period 0 in Lagoarde-Ségot (so period 1 in Lagoarde-Ségot is period 2 in your simulation)

  simE_long <- simE %>%
    pivot_longer(cols = -period) # turns the dataframe sim containing the results from the simulation into long format for plotting with ggplot2
  
  ### Macroeconomic dynamic under climate shock####
  # Includes figure 7.3 bottom-left and bottom-right
  
  fig_simE_macro_baseline <- simE_long %>%
    filter(name %in% c("Y", "Yd", "C_d", "H_s", "S", "D")) %>%
    ggplot(aes(x = period, y = value)) +
    geom_line(aes(linetype = name, color = name), linewidth = 1) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 10)) +
    xlab("Time period") +
    ylab("Value") +
    theme_bw(base_size = 18) +
    theme(
      axis.line = element_line(colour = "black", linewidth = 0.50),
      text = element_text(size = 18, family = "Arial"),
      axis.title.y = element_text(margin = margin(r = 10)),
      strip.background = element_blank(),
      strip.placement = "outside",
      legend.position = "bottom",
      legend.title = element_blank()
    )
  fig_simE_macro_baseline
  
  ggsave(
    file = "fig_simE_macro_baseline_SFCR.pdf", # exports the figure to a high resolution pdf in landscape format
    plot = fig_simE_macro_baseline,
    device = cairo_pdf,
    width = 297,
    height = 210,
    units = "mm",
    dpi = 600
  )

### Energy consumption####
# Figure 7.3 top-left in Lagoarde-Ségot

  fig_simE_energy_baseline <- simE_long %>% # top-left
    filter(name %in% c("E", "E_f", "E_r")) %>%
    ggplot(aes(x = period, y = value)) +
    geom_line(aes(linetype = name, color = name), linewidth = 1) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 10)) +
    xlab("Time period") +
    ylab("Value") +
    theme_bw(base_size = 18) +
    theme(
      axis.line = element_line(colour = "black", linewidth = 0.50),
      text = element_text(size = 18, family = "Arial"),
      axis.title.y = element_text(margin = margin(r = 10)),
      strip.background = element_blank(),
      strip.placement = "outside",
      legend.position = "bottom",
      legend.title = element_blank()
    )
  fig_simE_energy_baseline
  
  ggsave(
    file = "fig_simE_energy_baseline_SFCR.pdf", # exports the figure to a high resolution pdf in landscape format
    plot = fig_simE_energy_baseline,
    device = cairo_pdf,
    width = 297,
    height = 210,
    units = "mm",
    dpi = 600
  )

### CO2 emissions and temperature####

  # Figure 7.3 top-right

  # Contrary to what is written in the legend on figure 7.3 top-right, it is CO2 emissions in billions tonnes, not emissions per capita.
  fig_simE_CO2_baseline <- simE_long %>% # top-right
    filter(name %in% c("EMIS", "T_at")) %>%
    ggplot(aes(x = period, y = value)) +
    geom_line(aes(linetype = name, color = name), linewidth = 1) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 10)) +
    xlab("Time period") +
    ylab("Value") +
    theme_bw(base_size = 18) +
    theme(
      axis.line = element_line(colour = "black", linewidth = 0.50),
      text = element_text(size = 18, family = "Arial"),
      axis.title.y = element_text(margin = margin(r = 10)),
      strip.background = element_blank(),
      strip.placement = "outside",
      legend.position = "bottom",
      legend.title = element_blank()
    )
  fig_simE_CO2_baseline
  
  ggsave(
    file = "fig_simE_CO2_baseline_SFCR.pdf", # exports the figure to a high resolution pdf in landscape format
    plot = fig_simE_CO2_baseline,
    device = cairo_pdf,
    width = 297,
    height = 210,
    units = "mm",
    dpi = 600
  )

  # Step 8: Run sensitivity analysis for values of key parameters####

  # Hint: don't forget to pass the "initial" argument to the sfcr_multis function. If you do not, it will kill the effect of climate change on the economy because T_at - T_at0 will be approx. = to 0 and so will d_t.
    param_sens_simE <- seq(
      from = 0, # Defining the sequence of values for which we want to test model's sensitivity to parameters value
      to = 1,
      by = 0.1
    )
    simE_sens <- sfcr_expand(
      x = simE_param, # Assigning these range of values to the chosen parameter
      variable = alpha_2, # adjust the name of the parameter you want to play with
      values = param_sens_simE
    )
    simE_multi_bsl <- sfcr_multis(simE_sens, # Generating multiple baselines with each value of the chosen parameter
      simE_eqs,
      periods = 44, # adjust the number of periods
      initial = simE_initial
    )

  # Step 9: Visualise the sensitivity analysis results####
    
    colourCount <- length(simE_multi_bsl) # automatically adjusts number of colour to number of simulations
    getPalette <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(length(simE_multi_bsl), "PiYG"))


  ## Start by doing a 2D graph over the entire simulation period####
    simE_multi_bsl_long <- bind_rows(simE_multi_bsl) %>%
      mutate(simulation = as_factor(simulation)) %>%
      pivot_longer(cols = -c(period, simulation))
    
    variables_names <- as_labeller( # Adapt to the variables you want to plot
      c(
        H_s = "(b)~Public~debt~italic(H_s)", # figures are displayed in alphabetical order of chosen variable names, so adjust (a,b,c)
        EMIS = "(a)~CO2~emissions~~italic(EMIS)",
        Y = "(c)~Aggregate~income~italic(Y)"
      ),
      default = label_parsed
    )
    
    fig_simE_sens <- simE_multi_bsl_long %>%
      filter(name %in% c("Y", "H_s", "EMIS")) %>% # Adapt to the variables you want to plot
      ggplot(aes(x = period, y = value, color = simulation, linetype = simulation)) +
      geom_line(linewidth = 0.75) +
      scale_color_manual(bquote(Propensity ~ to ~ consume ~ out ~ of ~ wealth ~ italic(alpha[2])), # adjust with the name of the chosen parameter.
        values = getPalette(21),
        labels = as.character(param_sens_simE)
      ) +
      scale_linetype_manual(bquote(Propensity ~ to ~ consume ~ out ~ of ~ wealth ~ italic(alpha[2])), # adjust with the name of the chosen parameter.
        values = c(1:100),
        labels = as.character(param_sens_simE)
      ) +
      facet_wrap(~name,
        scales = "free_y",
        labeller = variables_names
      ) +
      xlab("Time period") +
      ylab("Value") +
      theme_bw(base_size = 18) +
      theme(
        axis.line = element_line(
          colour = "black",
          linewidth = 0.25
        ),
        panel.grid.major = element_line(
          colour = "grey",
          linewidth = 0.15
        ),
        panel.grid.minor = element_line(
          colour = "grey",
          linewidth = 0.1
        ),
        text = element_text(size = 18, family = "Arial"),
        axis.title.y = element_text(margin = margin(r = 10)),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = "bottom"
      )
    fig_simE_sens
    
    ggsave(
      file = "fig_simE_sensitivity_2D_SFCR.pdf",
      plot = fig_simE_sens,
      device = cairo_pdf,
      width = 297,
      height = 210,
      units = "mm",
      dpi = 600
    )

  ## Now do a 3D mesh graph ####
    
    # Plot the end-of-simulation values for variables of interest against the values of the parameter or other variables. You can choose whatever variables and parameters you wish to plot.

  values_endsimE <- subset(do.call(rbind, simE_multi_bsl),
    period == max(period),
    select = c("Y", "H_s", "alpha_2", "period") # Adjust the names of chosen variables and   parameter
  )
  
  # creating the 3D mesh graph
  simE3d <- plot_ly(
    data = values_endsimE,
    x = ~alpha_2,
    y = ~H_s,
    z = ~Y,
    type = "mesh3d",
    intensity = ~alpha_2, # adjust with the chosen parameter
    colorscale = "Viridis",
    showlegend = FALSE,
    showscale = TRUE,
    colorbar = list(
      title = list(text = "\u03B1<sub>2</sub>") # adjust with the chosen parameter
    )
  ) %>% # titles must be formulated in html to get italics and subscripts and in unicode to get greek letters
    layout(scene = list(
      xaxis = list(title = list(text = "Propensity to consume out of wealth \u03B1<sub>2</sub>")),
      yaxis = list(title = list(text = "Public debt <i>H<sub>s</sub></i>")),
      zaxis = list(title = list(text = "Aggregate income <i>Y</i>"))
    ))
  simE3d
  # exporting the figure as an interactive html file
  htmlwidgets::saveWidget(as_widget(simE3d), "fig_simE_sensitivity_3D_SFCR.html")
