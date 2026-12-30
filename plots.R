# BioRank | 3. Redraw the six experimental figures from result CSVs
# R console: source("plots.R"); run_plots()
# Command line: Rscript plots.R [simulation|semi_synthetic]
# No experiment is rerun. The output is results/plots/.
# The individual clock in the F-score panels is Hannum, as in the paper.
# The selected top clock for the model-based panels comes from the run.
run_plots <- function(which_part = c("all", "simulation", "semi_synthetic")) {
  which_part <- match.arg(which_part)
  jobs <- if (which_part == "all") c("simulation", "semi_synthetic") else which_part
  out <- file.path("results", "plots")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

  read_summary <- function(job, name) {
    path <- file.path("results", job, name)
    if (!file.exists(path)) stop("Missing ", path, ". Run Rscript ", job, ".R first.")
    read.csv(path, stringsAsFactors = FALSE)
  }

  # Mean local concordance by model, sex, signal strength, and one-year age bin.
  plot_local_c <- function() {
    suppressPackageStartupMessages({
      library(ggplot2)
      library(patchwork)
    })
    d <- read_summary("simulation", "local-c-by-age.csv")
    ages <- 10:17
    methods <- c("Weighted Average", "Brown", "MSAR", "MK-Depth",
                 "RMEM", "Mean-EAA", "PC1-EAA", "Top clock")
    settings <- data.frame(
      sex = c("female", "female", "male", "male"),
      rho2 = c(1, 0.5, 1, 0.5),
      file = c("local-c-index-rho=1forfourmodel-10to17.pdf",
               "weaker-4models-14and14.pdf", "male-strong-fourmodels.pdf",
               "male-weak.pdf"),
      stringsAsFactors = FALSE
    )
    stopifnot(nrow(d) == 1024L, all(is.na(d$local_C) | (d$local_C >= 0 & d$local_C <= 1)),
              !anyDuplicated(d[c("sex", "rho2", "model", "method", "age")]),
              all(d$sex %in% settings$sex), all(d$rho2 %in% settings$rho2),
              all(d$model %in% 1:4), all(d$method %in% methods), all(d$age %in% ages))
    d$method <- factor(d$method, levels = methods)
    cols <- setNames(c("#E41A1C", "#FF7F00", "#377EB8", "#4DAF4A",
                       "#A65628", "#854AB9", "#167C86", "#252525"), methods)
    shapes <- setNames(c(17, 15, 8, 18, 9, 16, 13, 1), methods)
    types <- setNames(c(rep("solid", 7), "dashed"), methods)

    panel <- function(dat, m) {
      key <- guide_legend(nrow = 3)
      ggplot(dat[dat$model == m, ],
             aes(age, local_C, group = method, color = method,
                 shape = method, linetype = method)) +
        geom_line(linewidth = 0.75, na.rm = TRUE) +
        geom_point(size = 2.4, na.rm = TRUE) +
        scale_color_manual(values = cols, breaks = methods, guide = key) +
        scale_shape_manual(values = shapes, breaks = methods, guide = key) +
        scale_linetype_manual(values = types, breaks = methods, guide = key) +
        scale_x_continuous(breaks = ages) +
        scale_y_continuous(labels = scales::label_number(accuracy = 0.01)) +
        labs(title = paste("Model", m), x = "Chronological age (years)",
             y = "Local C-index") +
        theme_bw(base_size = 12) +
        theme(panel.grid.minor = element_blank(),
              panel.grid.major = element_line(color = "gray92"),
              plot.title = element_text(face = "bold", hjust = 0.5),
              legend.title = element_blank(), legend.position = "bottom",
              legend.key.width = grid::unit(1.2, "cm"))
    }
    for (i in seq_len(nrow(settings))) {
      dat <- d[d$sex == settings$sex[i] & d$rho2 == settings$rho2[i], ]
      panels <- lapply(1:4, function(m) panel(dat, m))
      fig <- wrap_plots(panels, ncol = 2, guides = "collect") &
        theme(legend.position = "bottom")
      ggsave(file.path(out, settings$file[i]), plot = fig, device = pdf_device,
             width = 12, height = 11.5, units = "in", bg = "white")
    }
  }

  # The two F-score figures use the same panel dimensions and method key.
  plot_f_scores <- function() {
    d <- read_summary("semi_synthetic", "f-score.csv")
    d$method[d$method == "DNAmAgeHannum"] <- "Hannum"
    methods <- c("Weighted Average", "Brown", "MSAR", "MK-Depth",
                 "RMEM", "Mean-EAA", "PC1-EAA", "Hannum")
    d <- d[d$method %in% methods, ]
    models <- c("gaussian", "t1", "t3", "t5", "t10")
    sexes <- c("female", "male")
    sides <- c("fast", "slow")
    q <- (1:25) / 100
    stopifnot(setequal(d$model, models), setequal(d$sex, sexes),
              setequal(d$method, methods), setequal(d$side, sides), setequal(d$q, q),
              all(table(d$model, d$sex, d$side, d$method, d$q) == 1L),
              all(is.na(d$f_score) | (d$f_score >= 0 & d$f_score <= 1)))
    # An undefined mean (no nonempty tail in any replicate) leaves a gap.
    cols <- c("#006BA4", "#D86108", "#00845F", "#A44A94",
              "#885B42", "#C63B46", "#666C78", "#171717")
    shapes <- c(16, 17, 15, 18, 1, 2, 0, 5)
    types <- c(1, 1, 1, 1, 2, 3, 4, 2)
    pt_size <- c(.83, .97, .89, 1.03, .97, 1.05, .94, .98) * 1.31
    pt_size[1:4] <- pt_size[1:4] * 1.13
    lw <- c(1.97, 1.6, 1.66, 1.6, 1.6, 1.72, 1.66, 1.55)
    ink <- "#152635"
    axis_ink <- "#303F4A"
    family_name <- if (.Platform$OS.type == "windows" && capabilities("cairo")) "Arial" else "sans"
    labels <- list("Gaussian", expression(bolditalic(t)[bold(1)]),
                   expression(bolditalic(t)[bold(3)]), expression(bolditalic(t)[bold(5)]),
                   expression(bolditalic(t)[bold(10)]))
    tails <- c("Fast aging", "Slow aging")

    draw <- function(supplement) {
      nrows <- if (supplement) 3L else 2L
      w <- 14
      h <- if (supplement) 12.37 else 9.10
      filename <- if (supplement) "f-score-t3-t5-t10.pdf" else "f-score-gaussian-t1-large.pdf"
      pdf_device(file.path(out, filename), width = w, height = h, pointsize = 12,
                 family = family_name, bg = "white")
      on.exit(dev.off())
      left <- 1.19
      gap <- .68
      extra <- .12
      pw <- (w - left - .285 - 3 * gap - extra) / 4
      loc <- left + (pw + gap) * (0:3) + c(0, 0, extra, extra)
      low <- if (supplement) c(8.60, 5.33, 2.06) else c(5.33, 2.06)
      high <- low + 2.52
      dat <- d[d$model %in% models[if (supplement) 3:5 else 1:2], ]
      ymax <- if (any(dat$f_score > .8, na.rm = TRUE)) 1 else .8
      for (r in seq_len(nrows)) for (j in 1:4) {
        group <- ceiling(j / 2)
        sex <- sexes[1 + (j - 1) %% 2]
        side <- sides[if (supplement) group else r]
        model <- models[if (supplement) r + 2 else group]
        df <- dat[dat$model == model & dat$sex == sex & dat$side == side, ]
        yy <- vapply(methods, function(m) {
          z <- df[df$method == m, ]
          z$f_score[match(q, z$q)]
        }, numeric(25L))
        par(fig = c(loc[j]/w, (loc[j] + pw)/w, low[r]/h, high[r]/h),
            new = !(r == 1 && j == 1), mar = rep(0, 4), xaxs = "i", yaxs = "i",
            las = 1, lend = "round", ljoin = "round", family = family_name,
            cex = 1, tcl = -.21, mgp = c(2, .44, 0), xpd = FALSE)
        plot.new()
        plot.window(c(0, .25), c(0, ymax))
        yt <- seq(0, ymax, by = .2)
        xt <- (0:5) / 20
        abline(h = yt[-1], col = "#D6DFE6", lwd = .8)
        axis(1, xt, c("0", sprintf("%.2f", xt[-1])), col.axis = axis_ink,
             col = "#81919D", cex.axis = 1.16, gap.axis = 0)
        axis(2, yt, sprintf("%.1f", yt), col.axis = axis_ink, col = "#81919D", cex.axis = 1.19)
        for (i in 8:1) lines(q, yy[, i], lty = types[i], lwd = lw[i], col = cols[i])
        # All 25 estimates enter each curve. Only the marker locations are staggered.
        for (i in 8:1) {
          use <- seq(c(4, 8, 2, 5, 3, 6, 1, 7)[i], 24, by = 8)
          points(q[use], yy[use, i], cex = pt_size[i], pch = shapes[i],
                 lwd = 1.56, col = cols[i], xpd = NA)
        }
      }
      par(fig = c(0, 1, 0, 1), new = TRUE, mar = rep(0, 4), xaxs = "i", yaxs = "i",
          family = family_name, xpd = NA)
      plot.new()
      plot.window(c(0, w), c(0, h))
      for (g in 1:2) {
        xx <- loc[2*g - 1]
        xend <- loc[2*g] + pw
        text((xx + xend)/2, h - .31, if (supplement) tails[g] else labels[[g]],
             font = 2, cex = 1.5, col = ink)
        segments(xx - .07, h - .59, xend + .06, h - .59, col = "#84949E", lwd = 1.12)
      }
      for (r in seq_len(nrows)) {
        cy <- (low[r] + high[r]) / 2
        if (supplement) {
          text(.22, cy, labels[[r + 2]], cex = 1.62, col = ink)
        } else {
          text(.20, cy, tails[r], srt = 90, font = 2, cex = 1.58, col = ink)
        }
        text(.54, cy, "F-score", srt = 90, font = 2, cex = 1.32, col = axis_ink)
        for (j in 1:4)
          text(loc[j] + pw/2, high[r] + .245, if (j %% 2 == 1) "Female" else "Male",
               font = 2, cex = 1.26, col = ink)
      }
      text(w/2, 1.50, expression(bold("Tail fraction, ") * italic(q)), cex = 1.35, col = ink)
      for (i in 1:8) {
        xx <- c(1.88, 6.50, 9.98)[(i - 1L) %/% 3L + 1L]
        yy <- 1.06 - .40 * ((i - 1L) %% 3L)
        segments(xx, yy, xx + .58, yy, lwd = lw[i], lty = types[i], col = cols[i])
        points(xx + .29, yy, cex = pt_size[i] * 1.03, pch = shapes[i], lwd = 1.55, col = cols[i])
        text(xx + .735, yy, methods[i], adj = c(0, .5), font = 2, cex = 1.32, col = "#12191F")
      }
    }
    draw(FALSE)
    draw(TRUE)
  }

  if ("simulation" %in% jobs) plot_local_c()
  if ("semi_synthetic" %in% jobs) plot_f_scores()
  message("Figures saved in ", out)
  invisible(out)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 1L) stop("Usage: Rscript plots.R [simulation|semi_synthetic]")
  if (length(args)) run_plots(args[1L]) else run_plots()
}
