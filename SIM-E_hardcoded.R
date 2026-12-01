rm(list=ls(all=TRUE))#Erase from R environment all variables created previously
cat("\014") #Clean the terminal


library(tidyverse)
library(RColorBrewer)
library(plotly)
library(ggthemes)
library(htmlwidgets)

#Introduction####

  #Code by Louison Cahen-Fourot (lcahenfo@ruc.dk) from Lagoarde-Ségot, T. (2025). Introduction to Ecological Macroeconomic Modeling. In T. Lagoarde-Ségot (Ed.), Ecological Economics and Finance: An Introduction to Sustainable Monetary and Financial Systems (pp. 63–72). Springer Nature Switzerland. https://doi.org/10.1007/978-3-031-71249-4_7

  #This code is primarily for pedagogical purpose to train students in ecological stock-flow consistent modelling.

  #Note 1: I suggest to start with the SFCR code before working with this one. The structure of the code with SFCR is a bit simpler than this one.
  
  #Note 2: this code is not coded in the simplest way because it is partially optimized to improve speed. At present this code runs almost as fast as the SFCR code (on an old i7 16gb ram MacBook Pro from early 2015). It could be optimized further, for instance through adopting a more matrix-like writing for the equations in run_bsl to speed up R further. This would make the code less easily readable however. Another powerful optimization would be to rewrite run_bsl and run_sensitivity entirely in C++ using Rcpp. This would speed up the code considerably. It is not useful for small models such as SIM-E. Such optimization can be very useful to run larger models and many sensitivity analyses. Finally, for larger models, parallelization may make sense as well.
  
  #Note 3: there isn't only one way to "hard-code" a model. This code is one way among many others.
  
  #Note 4: in the SFCR code, we use the Broyden algorithm as a solver, as you can see in function sfcr_baseline(method) (if you want to play around with solvers, you can change it to Gauss-Seidel or Newton-Raphson), while this code uses Gauss-Seidel. Broyden is nearly always faster and better at converging than Gauss-Seidel and would be the sensible choice for a more complex model. The code would need to be written differently however: for pedagogical purposes, the code below uses iterations over loops, which corresponds to Gauss-Seidel.
  
  #Step 1: Set the parameters of the simulation####
    
    t_periods <- 44
    max_iter = 200
    tol = 1e-10
  
  #Step 2: For each endogenous variable in the model, create a vector of length T####
    
    varsimE <- c(#***Economic variables**
      "T_s","Yd","WB","C_d","H_h","N_s","N_d","C_s","G_s","Y","T_d", "H_s","V_h","V_g","S","D",
              #***Energy and climate variables***
              "E","E_f","E_r","EMIS","CO2_cum","T_at","d_t")
    
    idvar <- as.list(setNames(seq_along(varsimE), varsimE)) # creates a numerical index for each variable. This speeds up the code as R does not need to access variables by their name. Useful for optimizing the simulation functions below.
    
  #Step 3: Indicate the values for parameters and initial values for the variables####
    
    #Parameters and variables bundled in a list
    
    param <- list(#***Economic parameters***
      G_d = 20,
      W = 1,
      alpha_1 = 0.6,
      alpha_2 = 0.4,
      theta = 0.2,
      #***Energy and climate parameters***
      eps = 7.65, #energy intensity of GDP
      mu = 0.05, #share of renewables in energy mix
      omega = 0.15, #CO2 intensity of fossil energy consumption
      tho = 0.000864, #Temperature coefficient of CO2 emissions
      T_at0 = 13 #temperature that would have been observed in the absence of industrial carbon emissions since the simulation began
      )
  
  #Step 4: Set up the baseline simulation function####
    
    #Implements the solver
    
    run_bsl_simE <- function(param,
                        vars,
                        t_periods,
                        max_iter,
                        tol,
                        param_updates = NULL,
                        init_values = NULL) {
      
      # Local copy of parameters
      param_local <- param
      
      # Update one or several parameters if requested
      if (!is.null(param_updates)) {
        if (!all(names(param_updates) %in% names(param_local))) {
          stop("Unknown parameter name in param_updates.")
        }
        param_local[names(param_updates)] <- param_updates
      }
      
      # We create a matrix to store all the endogenous variables and pre-allocate memory.
      simE <- matrix(NA_real_, #initial values before any other value is allocated. 
                    nrow = t_periods, #number of rows equal number of periods.
                    ncol = length(varsimE), #one column per variable
                    dimnames = list(NULL, varsimE)) #gives name to dimensions: here there is no name for rows and the name of columns are those stored in varsimE.
      
      simE[1, ] <- 0  # Initial values at period 1. You can adjust if you wish to allocate specific starting values to some variables.
      
      # Optional user-defined initial values
      if (!is.null(init_values)) {
        if (!all(names(init_values) %in% varsimE)) {
          stop("Unknown variable name in init_values.")
        }
        simE[1, names(init_values)] <- unlist(init_values)
      }
      
      # Time loop
      for (t in 2:t_periods) {
        
        lag  <- simE[t - 1, ]
        curr <- lag   # starting guess
        
        for (it in 1:max_iter) {
          
          curr_old <- curr
          
          
          # --- INLINE EQUATIONS USING SCALARS ---
          
          # Load all needed old values as scalars for variables used as inputs in further calculations
          #***Economic variables***
          T_d <- curr[idvar$T_d]
          WB  <- curr[idvar$WB]
          T_s <- curr[idvar$T_s]
          N_s <- curr[idvar$N_s]
          N_d <- curr[idvar$N_d]
          C_d <- curr[idvar$C_d]
          Y   <- curr[idvar$Y]
          lag_H_h <- lag[idvar$H_h]
          lag_H_s <- lag[idvar$H_s]
          #***Energy and climate variables***
          d_t <- curr[idvar$d_t]
          lag_T_at <- lag[idvar$T_at]
          lag_CO2_cum <- lag[idvar$CO2_cum]

          # Compute new values
          #***Economic variables***
          T_s <- T_d
          Yd  <- WB - T_s
          WB  <- param_local$W * N_s
          C_d <- param_local$alpha_1 * Yd + param_local$alpha_2 * lag_H_h - d_t
          H_h <- Yd - C_d + lag_H_h
          N_s <- N_d
          N_d <- Y / param_local$W
          C_s <- C_d
          G_s <- param_local$G_d
          Y   <- C_s + G_s
          T_d <- param_local$theta * param_local$W * N_s
          H_s <- param_local$G_d - T_d + lag_H_s
          V_h <- H_h
          V_g <- H_s
          S   <- Yd - C_d
          D   <- T_d - param_local$G_d
          #***Energy and climate variables***
          E <- param_local$eps*Y
          E_f <- (1-param_local$mu)*E
          E_r <- param_local$mu*E
          EMIS <- param_local$omega*E_f
          CO2_cum <- lag_CO2_cum + EMIS
          T_at <- lag_T_at + param_local$tho*EMIS
          d_t <- exp(T_at-param_local$T_at0)
          
          # Write the computed values back in the vector
          #***Economic variables***
          curr[idvar$T_s] <- T_s
          curr[idvar$Yd]  <- Yd
          curr[idvar$WB]  <- WB
          curr[idvar$C_d] <- C_d
          curr[idvar$H_h] <- H_h
          curr[idvar$N_s] <- N_s
          curr[idvar$N_d] <- N_d
          curr[idvar$C_s] <- C_s
          curr[idvar$G_s] <- G_s
          curr[idvar$Y]   <- Y
          curr[idvar$T_d] <- T_d
          curr[idvar$H_s] <- H_s
          curr[idvar$V_h] <- V_h
          curr[idvar$V_g] <- V_g
          curr[idvar$S]   <- S
          curr[idvar$D]   <- D
          #***Energy and climate variables***
          curr[idvar$E] <- E
          curr[idvar$E_f] <- E_f
          curr[idvar$E_r] <- E_r
          curr[idvar$EMIS] <- EMIS
          curr[idvar$CO2_cum] <- CO2_cum
          curr[idvar$T_at] <- T_at
          curr[idvar$d_t] <- d_t
          
          # Testing convergence
          err <- max(abs(curr - curr_old))
          if (err < tol) break
        }
        
        simE[t, ] <- curr
      }
      
      simE <- as.data.frame(simE)
      simE$period <- seq_len(t_periods)#adds a column with the periods
      simE
    }
  
  #Step 5: Run the model####
    
    #Calls the function
    simE <- run_bsl_simE(
      param = param,
      #eqs = #eqs,
      vars = varsimE,
      t_periods = t_periods,
      max_iter = max_iter,
      tol = tol,
      init_values = list(T_at = 13, #inputing initial values for given variables
                         d_t = 1)
    )
  
  #Step 6: Check stock-flow consistency####
    
    all.equal(simE$H_h, # If the model is SFC, it should yield a mean relative difference of approx. 0. Alternatively you can comment out the tolerance argument: all.equal will print TRUE or FALSE (it should print TRUE if the model is SFC). A value of approx. 1.5e-8 is used to estimate if the two variables are equal. Setting a tolerance level yourself changes that value.
              simE$H_s,
              tolerance = tol)
    
  #Step 7: Check your results####
    
    #compare them to Lagoarde-Ségot (2025, figure 7.3)
    
  #Step 8: Visualize baseline results####
    
    #Don't be surprised if the value of some variable such as public deficit at period 1 is different from their value in Lagoarde-Ségot. This is because R initializes the model in period 1 where all variables have a value of 0, except those for which you set an initial value. This initialisation is done in period 0 in Lagoarde-Ségot (so period 1 in Lagoarde-Ségot is period 2 in your simulation)
    
    simE_long <- simE %>%
      pivot_longer(cols = -period) #turns the dataframe sim containing the results from the simulation into long format for plotting with ggplot2
    
    ###Macroeconomic dynamic under climate shock####
      #Includes figure 7.3 bottom-left and bottom-right
    
    fig_simE_macro_baseline <- simE_long %>%
      filter(name %in% c("Y", "Yd","C_d","H_s","S", "D")) %>%
      ggplot(aes(x = period, y = value)) + 
      geom_line(aes(linetype = name, color = name),linewidth=1) + 
      scale_y_continuous(breaks = scales::breaks_pretty(n = 10)) +
      xlab("Time period") +
      ylab("Value") +
      theme_bw(base_size=18) +
      theme(axis.line = element_line(colour = 'black', linewidth=0.50),
            text=element_text(size=18,  family="Arial"),
            axis.title.y = element_text(margin = margin(r = 10)),
            strip.background = element_blank(), 
            strip.placement = "outside",
            legend.position = "bottom",
            legend.title=element_blank()
      )
    fig_simE_macro_baseline
    
    ggsave(file="fig_simE_macro_baseline_hardcoded.pdf", #exports the figure to a high resolution pdf in landscape format
           plot = fig_simE_macro_baseline,
           device = cairo_pdf,
           width = 297,
           height = 210,
           units = "mm",
           dpi = 600
    )
    
    ###Energy consumption####
    
    fig_simE_energy_baseline <- simE_long %>% #top-left
      filter(name %in% c("E", "E_f","E_r")) %>%
      ggplot(aes(x = period, y = value)) + 
      geom_line(aes(linetype = name, color = name),linewidth=1) + 
      scale_y_continuous(breaks = scales::breaks_pretty(n = 10)) +
      xlab("Time period") +
      ylab("Value") +
      theme_bw(base_size=18) +
      theme(axis.line = element_line(colour = 'black', linewidth=0.50),
            text=element_text(size=18,  family="Arial"),
            axis.title.y = element_text(margin = margin(r = 10)),
            strip.background = element_blank(), 
            strip.placement = "outside",
            legend.position = "bottom",
            legend.title=element_blank()
      )
    fig_simE_energy_baseline
    
    ggsave(file="fig_simE_energy_baseline_hardcoded.pdf", #exports the figure to a high resolution pdf in landscape format
           plot = fig_simE_energy_baseline,
           device = cairo_pdf,
           width = 297,
           height = 210,
           units = "mm",
           dpi = 600
    )
    
    ###CO2 emissions and temperature####
    #Figure 7.3 top-right
    #Contrary to what is written in the legend on figure 7.3 top-right, it is CO2 emissions in billions tonnes, not emissions per capita.
    fig_simE_CO2_baseline <- simE_long %>% #top-right
      filter(name %in% c("EMIS", "T_at")) %>%
      ggplot(aes(x = period, y = value)) + 
      geom_line(aes(linetype = name, color = name),linewidth=1) + 
      scale_y_continuous(breaks = scales::breaks_pretty(n = 10)) +
      xlab("Time period") +
      ylab("Value") +
      theme_bw(base_size=18) +
      theme(axis.line = element_line(colour = 'black', linewidth=0.50),
            text=element_text(size=18,  family="Arial"),
            axis.title.y = element_text(margin = margin(r = 10)),
            strip.background = element_blank(), 
            strip.placement = "outside",
            legend.position = "bottom",
            legend.title=element_blank()
      )
    fig_simE_CO2_baseline
    
    ggsave(file="fig_simE_CO2_baseline_hardcoded.pdf", #exports the figure to a high resolution pdf in A4 landscape format
           plot = fig_simE_CO2_baseline,
           device = cairo_pdf,
           width = 297,
           height = 210,
           units = "mm",
           dpi = 600
    )
    
  #Step 9: Set up the sensitivity analysis function####
    
    param_sens_simE <- seq(from = 0, #Defining the sequence of values for which we want to test the model's sensitivity to parameters value
                      to = 1,
                      by = 0.1)
    
    #defining a function to run model multiple times
    run_sensitivity_simE <- function(param_name, # name of the parameter to test
                                param, #list of baseline parameter values
                                values, # vector of values for the parameter we're interested to test the sensitivity to
                                #eqs, # list of model equations
                                vars, #vector of endogenous variable names
                                t_periods, #number of periods in the simulation
                                param_updates = NULL, #no used here; optional overrides
                                max_iter, #max iterations per period
                                tol, #convergence tolerance
                                init_values= NULL # optional initial values for first period
    ) {
      
      if (!param_name %in% names(param)) { # check that parameter's name exists in param
        stop("param_name is not a valid parameter name.") # stop if parameter does not exist
      }
      
      simEs <- lapply(seq_along(values), function(i) { # sims contains the dataframes for each simulation
        
        run <- run_bsl_simE( # run simulations using run_bsl()
          param = param, # baseline parameters
          vars = varsimE, # variable names
          t_periods = t_periods, # number of periods
          param_updates = setNames(list(values[i]), param_name), # update only the value of the tested parameter
          max_iter = max_iter, # solver maximum iterations
          tol = tol, #convergence tolerance
          init_values = init_values # initial values if provided
        )
        
        #Add columns: run index + tested parameter
        run$run_id <- i
        run[[param_name]] <- values[i]
        run # this line is necessary to report the whole dataframe with simulations and not only the values of the parameter of interest. This is because lapply will only return the last variable evaluated.
      }
      )
      
      # Final bind
      results <- do.call(rbind,simEs)
      rownames(results) <- NULL
      
      results # contains all simulations binded together. As above, this line is necessary to report the whole dataframe with simulations and not only the values of the parameter of interest. This is because lapply will only return the last variable evaluated.
    }
    
  #Step 10: Run the sensitivity analysis####
    
    simE_multi_bsl <- run_sensitivity_simE(
      param_name = "alpha_2", # #adjust with the name of the parameter you want to play with
      values = param_sens_simE,
      param = param,
      vars = varsimE,
      t_periods = t_periods,
      max_iter = max_iter,
      tol = tol,
      init_values = list(T_at = 13, #inputing initial values for given variables
                         d_t = 1)
    )
    
  #Step 11: Visualize sensitivity analysis results####
    
    colourCount <- n_distinct(simE_multi_bsl$run_id) #automatically adjusts the number of colours to the number of simulations
    getPalette <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(n_distinct(simE_multi_bsl$run_id), "PiYG"))
    
    ##Start by doing a 2D graph over the entire simulation period####
    simE_multi_bsl_long <- simE_multi_bsl %>%
      mutate(run_id = as_factor(run_id), #necessary to turn run_id into a category, otherwise generates an error when issuing the figure because ggplot2 will read it as continuous values
             #period= as.integer(period) #necessary, otherwise ggplot2 will not generate the figure properly as the period column would be a character chain instead of numbers.
      ) %>%
      pivot_longer(cols = -c(period, run_id))
    
    variables_names <- as_labeller( #Adapt to the variables you want to plot
      c(
        H_s = "(a)~Public~debt~italic(H[s])", #figures are displayed in alphabetical order of chosen variable names, so adjust (a,b,c)
        EMIS = "(a)~CO2~emissions~~italic(EMIS)",
        Y = "(b)~Aggregate~income~italic(Y)"
      ),
      default=label_parsed
    )
    
    fig_simE_sens <- simE_multi_bsl_long %>%
      filter(name %in% c("Y", "H_s", "EMIS")) %>% #Adapt to the variables you want to plot
      ggplot(aes(x = period, y = value, color = run_id, linetype=run_id)) +
      geom_line(linewidth=0.75) +
      scale_color_manual(bquote(Propensity~to~consume~out~of~wealth~italic(alpha[2])), #adjust with the name of the chosen parameter.
                         values = getPalette(21),
                         labels = as.character(param_sens_simE)) +
      scale_linetype_manual(bquote(Propensity~to~consume~out~of~wealth~italic(alpha[2])),  #adjust with the name of the chosen parameter.
                            values = c(1:100),
                            labels = as.character(param_sens_simE)) +
      facet_wrap(~ name, 
                 scales = 'free_y', 
                 labeller = variables_names) +
      xlab("Time period") + 
      ylab("Value") +
      theme_bw(base_size=18) +
      theme(axis.line = element_line(colour = 'black',
                                     linewidth=0.25),
            panel.grid.major = element_line(colour = 'grey',
                                            linewidth=0.15),
            panel.grid.minor = element_line(colour = 'grey',
                                            linewidth=0.1),
            text=element_text(size=18,  family="Arial"),
            axis.title.y = element_text(margin = margin(r = 10)),
            strip.background = element_blank(),
            strip.placement = "outside",
            legend.position = "bottom")
    fig_simE_sens
    
    ggsave(file="fig_simE_sensitivity_2D_hardcoded.pdf",
           plot = fig_simE_sens,
           device = cairo_pdf,
           width = 297,
           height = 210,
           units = "mm",
           dpi = 600
    )
    
    ##Now do a 3D mesh graph####
    
    #extracting last row to keep only end-of-simulation values
    values_endsimE <- simE_multi_bsl[simE_multi_bsl$period == max(simE_multi_bsl$period),
                                     c("Y","H_s","alpha_2","period") #Adjust the names of chosen variables and paremeter
                                     ]
    #creating the 3D mesh graph
    simE3d <- plot_ly(
      data = values_endsimE,
      x = ~alpha_2,
      y = ~H_s,
      z = ~Y,
      type = 'mesh3d',
      intensity = ~alpha_2, #adjust with the chosen parameter
      colorscale = "Viridis",
      showlegend = FALSE,
      showscale = TRUE,
      colorbar = list(
        title = list(text = "\u03B1<sub>2</sub>")
      )
    ) %>% #titles must be formulated in html to get italics and subscripts and in unicode to get greek letters
      layout(scene = list(xaxis= list(title= list(text="Propensity to consume out of wealth \u03B1<sub>2</sub>")),
                          yaxis=list(title= list(text="Public debt <i>H<sub>s</sub></i>")),
                          zaxis=list(title= list(text="Aggregate income <i>Y</i>"))
                          )
            )
    simE3d
    # exporting the figure as an interactive html file
    htmlwidgets::saveWidget(as_widget(simE3d), "fig_simE_sensitivity_3D_hardcoded.html")


