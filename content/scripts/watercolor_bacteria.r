watercolor_bacteria <- function(seed = NULL,
                                palette = "agar_teal",
                                n_cells = 45,
                                morph = "all",
                                flagella = TRUE,
                                dense_side = c("none", "right", "left", "bottom", "top"),
                                fade_power = 2.2) {
  if (!is.null(seed)) set.seed(seed)
  dense_side <- match.arg(dense_side)
  
  # Expand morph groups and individual arrangement names
  morph_groups <- list(
    cocci   = c("coccus", "diplococci", "tetrad", "sarcina",
                "streptococci", "staphylococci"),
    bacilli = c("bacillus", "diplobacilli", "streptobacilli",
                "coccobacilli", "palisades"),
    spiral  = c("vibrio", "spirilla", "spirochetes")
  )
  all_morphs <- unlist(morph_groups, use.names = FALSE)
  
  resolve_morphs <- function(m) {
    m <- tolower(m)
    m[m == "pallisades"] <- "palisades"
    out <- character(0)
    for (item in m) {
      if (item %in% c("all", "mixed")) {
        out <- c(out, all_morphs)
      } else if (item %in% names(morph_groups)) {
        out <- c(out, morph_groups[[item]])
      } else if (item %in% all_morphs) {
        out <- c(out, item)
      } else {
        stop(
          "Unknown morphology: '", item, "'. Valid options: ",
          paste(c("all", names(morph_groups), all_morphs), collapse = ", ")
        )
      }
    }
    unique(out)
  }
  active_morphs <- resolve_morphs(morph)
  
  # [1] paper/media base, [2] soft agar wash, [3..6] cell pigment tones
  palettes <- list(
    agar_teal  = c("#F7F3EB", "#D5E5E3", "#7BB0B2", "#43828E", "#265968", "#153340"),
    gram_stain = c("#FAF6F0", "#EEDFE9", "#D988A6", "#B35B8F", "#723D87", "#3D1F57"),
    petri_moss = c("#F4F3EC", "#DDE6D5", "#96B589", "#5B8762", "#345C45", "#1C3628"),
    darkfield  = c("#141C24", "#1D2E3D", "#2E6D7E", "#4FA6AE", "#7ED4C0", "#C4EFE0")
  )
  cols <- if (is.null(palette)) {
    sample(palettes, 1)[[1]]
  } else if (length(palette) == 1 && palette %in% names(palettes)) {
    palettes[[palette]]
  } else {
    palette
  }
  cell_cols <- cols[3:length(cols)]
  
  old_par <- par(mar = c(0, 0, 0, 0), bg = cols[1])
  on.exit(par(old_par), add = TRUE)
  
  plot.new()
  pin <- par("pin")
  W   <- 10
  H   <- W * (pin[2] / pin[1]) # Equal x/y scale keeps shapes true at any aspect ratio
  plot.window(xlim = c(0, W), ylim = c(0, H), xaxs = "i", yaxs = "i")
  
  # Gradient coordinate: 1 at dense_side, 0 at the opposite open edge
  grad_pos <- function(px, py) {
    switch(dense_side,
           right  = px / W,
           left   = 1 - px / W,
           bottom = 1 - py / H,
           top    = py / H,
           none   = 1
    )
  }
  
  grad_alpha <- function(px, py) {
    if (dense_side == "none") return(1)
    t <- grad_pos(px, py)
    pmax(0, pmin(1, (t - 0.20) / 0.58))^1.4
  }
  
  # Rotate local coordinates (lx, ly) around (0, 0) and translate to (cx, cy)
  rot_shift <- function(lx, ly, cx, cy, angle) {
    ca <- cos(angle); sa <- sin(angle)
    list(
      x = cx + lx * ca - ly * sa,
      y = cy + lx * sa + ly * ca
    )
  }
  
  # Precompute unit normal offsets for a circle (coccus)
  make_circle_shape <- function(cx, cy) {
    th <- seq(0, 2 * pi, length.out = 33)[-33]
    list(
      bx = rep(cx, length(th)),
      by = rep(cy, length(th)),
      ux = cos(th),
      uy = sin(th)
    )
  }
  
  # Precompute unit normal offsets + rounded endcaps for any centerline polyline
  # (used for rods, coccobacilli, vibrios, spirilla, and spirochetes)
  make_ribbon_shape <- function(xc, yc) {
    n <- length(xc)
    tx <- numeric(n); ty <- numeric(n)
    tx[1] <- xc[2] - xc[1];         ty[1] <- yc[2] - yc[1]
    tx[n] <- xc[n] - xc[n - 1];     ty[n] <- yc[n] - yc[n - 1]
    if (n > 2) {
      tx[2:(n - 1)] <- xc[3:n] - xc[1:(n - 2)]
      ty[2:(n - 1)] <- yc[3:n] - yc[1:(n - 2)]
    }
    mag <- sqrt(tx^2 + ty^2)
    mag[mag == 0] <- 1
    ux_t <- tx / mag; uy_t <- ty / mag
    nx   <- -uy_t;    ny   <- ux_t
    
    ang_end   <- atan2(uy_t[n], ux_t[n])
    ang_start <- atan2(uy_t[1], ux_t[1])
    t_end     <- seq(ang_end + pi / 2, ang_end - pi / 2, length.out = 10)[2:9]
    t_start   <- seq(ang_start - pi / 2, ang_start - 3 * pi / 2, length.out = 10)[2:9]
    
    list(
      bx = c(xc, rep(xc[n], length(t_end)), rev(xc), rep(xc[1], length(t_start))),
      by = c(yc, rep(yc[n], length(t_end)), rev(yc), rep(yc[1], length(t_start))),
      ux = c(nx, cos(t_end), -rev(nx), cos(t_start)),
      uy = c(ny, sin(t_end), -rev(ny), sin(t_start))
    )
  }
  
  # Helper: delicate wavy flagella emerging from a cell pole along out_ang
  draw_flagella <- function(px, py, out_ang, rad, t_len, col, focus,
                            alpha_scale = 1, n_tails = 1) {
    if (alpha_scale < 0.04) return(invisible(NULL))
    u <- seq(0, 1, length.out = 32)
    for (f in seq_len(n_tails)) {
      amp    <- max(0.035, rad * runif(1, 0.30, 0.58))
      cycles <- runif(1, 1.3, 2.3)
      phase  <- runif(1, 0, 2 * pi)
      lx     <- rad * 0.85 + u * t_len
      ly     <- (f - (n_tails + 1) / 2) * rad * 0.42 +
        amp * (u^0.65) * sin(u * cycles * 2 * pi + phase)
      pt     <- rot_shift(lx, ly, px, py, out_ang)
      lines(
        pt$x, pt$y,
        col = adjustcolor(col, alpha.f = (if (focus) 0.34 else 0.10) * alpha_scale),
        lwd = 0.8
      )
    }
  }
  
  # Core watercolor painter for any precomputed shape (circle or ribbon)
  paint_shape <- function(shape, rad, col, focus = TRUE, alpha_scale = 1,
                          rim_lwd = 1.0) {
    if (alpha_scale < 0.04) return(invisible(NULL))
    n_pts <- length(shape$bx)
    
    # Soft outer bleed halo
    for (h in 1:3) {
      sc <- runif(1, 1.06, 1.18)
      jx <- rnorm(1, 0, rad * 0.07)
      jy <- rnorm(1, 0, rad * 0.07)
      polygon(
        shape$bx + jx + (rad * sc) * shape$ux,
        shape$by + jy + (rad * sc) * shape$uy,
        col = adjustcolor(col, alpha.f = (if (focus) 0.04 else 0.025) * alpha_scale),
        border = NA
      )
    }
    
    # Layered interior watercolor washes
    n_washes   <- if (focus) 10 else 6
    wash_alpha <- (if (focus) 0.088 else 0.034) * alpha_scale
    for (w in seq_len(n_washes)) {
      sc  <- runif(1, 0.86, 1.04)
      wob <- 1 + runif(1, -0.035, 0.035) *
        sin(seq(0, 6 * pi, length.out = n_pts) + runif(1, 0, 6))
      jx  <- rnorm(1, 0, rad * 0.07)
      jy  <- rnorm(1, 0, rad * 0.07)
      polygon(
        shape$bx + jx + (rad * sc * wob) * shape$ux,
        shape$by + jy + (rad * sc * wob) * shape$uy,
        col = adjustcolor(col, alpha.f = wash_alpha), border = NA
      )
    }
    
    # Wet-on-wet center lift + crisp pigment-drying membrane rim
    if (focus) {
      for (k in 1:3) {
        sc <- runif(1, 0.44, 0.66)
        jx <- rnorm(1, 0, rad * 0.04)
        jy <- rnorm(1, 0, rad * 0.04)
        polygon(
          shape$bx + jx + (rad * sc) * shape$ux,
          shape$by + jy + (rad * sc) * shape$uy,
          col = adjustcolor(cols[1], alpha.f = 0.13 * alpha_scale), border = NA
        )
      }
      rx <- shape$bx + rad * shape$ux
      ry <- shape$by + rad * shape$uy
      lines(
        c(rx, rx[1]), c(ry, ry[1]),
        col = adjustcolor(col, alpha.f = 0.58 * alpha_scale), lwd = rim_lwd
      )
    }
  }
  
  # Convenience primitives
  draw_coccus <- function(cx, cy, rad, col, focus = TRUE, alpha_scale = 1) {
    a <- alpha_scale * grad_alpha(cx, cy)
    if (a < 0.04) return(invisible(NULL))
    paint_shape(make_circle_shape(cx, cy), rad, col, focus, a)
  }
  
  draw_rod <- function(cx, cy, len, rad, angle, col, focus = TRUE,
                       alpha_scale = 1, with_flagella = FALSE) {
    a <- alpha_scale * grad_alpha(cx, cy)
    if (a < 0.04) return(invisible(NULL))
    pts <- rot_shift(c(-len / 2, len / 2), c(0, 0), cx, cy, angle)
    if (with_flagella) {
      draw_flagella(
        pts$x[1], pts$y[1], angle + pi, rad,
        t_len = runif(1, 0.85, 1.55) * (len + 2 * rad),
        col = col, focus = focus, alpha_scale = a, n_tails = sample(1:2, 1)
      )
    }
    paint_shape(make_ribbon_shape(pts$x, pts$y), rad, col, focus, a)
  }
  
  # --- Morphology spawner covering all 14 arrangements ---
  spawn_organism <- function(cx, cy, kind, focus = TRUE) {
    if (grad_alpha(cx, cy) < 0.04) return(invisible(NULL))
    
    # Gently blur foreground organisms drifting into the edge-fade transition zone
    if (focus && dense_side != "none") {
      t <- grad_pos(cx, cy)
      if (t < 0.62 && runif(1) > (t - 0.20) / 0.42) focus <- FALSE
    }
    
    scale_f <- if (focus) 1 else runif(1, 1.15, 1.40)
    col     <- cell_cols[sample.int(length(cell_cols), 1)]
    angle   <- runif(1, 0, 2 * pi)
    
    # ===== COCCI ARRANGEMENTS =====
    if (kind == "coccus") {
      rad <- runif(1, 0.13, 0.21) * scale_f
      draw_coccus(cx, cy, rad, col, focus)
      
    } else if (kind == "diplococci") {
      rad  <- runif(1, 0.12, 0.18) * scale_f
      off  <- rad * 0.90
      pts  <- rot_shift(c(-off, off), c(0, 0), cx, cy, angle)
      draw_coccus(pts$x[1], pts$y[1], rad, col, focus)
      draw_coccus(pts$x[2], pts$y[2], rad * runif(1, 0.94, 1.04), col, focus)
      
    } else if (kind == "tetrad") {
      rad <- runif(1, 0.11, 0.15) * scale_f
      off <- rad * 0.88
      pts <- rot_shift(c(-off, off, -off, off), c(-off, -off, off, off), cx, cy, angle)
      for (k in 1:4) {
        draw_coccus(pts$x[k], pts$y[k], rad * runif(1, 0.95, 1.05), col, focus)
      }
      
    } else if (kind == "sarcina") {
      # 2x2x2 cuboidal packet of 8 cocci (back 4 shifted for 3D depth, then front 4)
      rad   <- runif(1, 0.095, 0.13) * scale_f
      off   <- rad * 0.86
      depth <- rad * 0.62
      lx    <- c(-off, off, -off, off)
      ly    <- c(-off, -off, off, off)
      back  <- rot_shift(lx + depth, ly + depth, cx, cy, angle)
      front <- rot_shift(lx, ly, cx, cy, angle)
      for (k in 1:4) draw_coccus(back$x[k],  back$y[k],  rad * 0.96, col, focus, alpha_scale = 0.78)
      for (k in 1:4) draw_coccus(front$x[k], front$y[k], rad,        col, focus, alpha_scale = 1.0)
      
    } else if (kind == "streptococci") {
      rad <- runif(1, 0.10, 0.145) * scale_f
      n_c <- sample(5:8, 1)
      px  <- cx; py <- cy; ang <- angle
      for (k in seq_len(n_c)) {
        draw_coccus(px, py, rad * runif(1, 0.92, 1.06), col, focus)
        ang <- ang + rnorm(1, 0, 0.34)
        px  <- px + (rad * 1.78) * cos(ang)
        py  <- py + (rad * 1.78) * sin(ang)
      }
      
    } else if (kind == "staphylococci") {
      # Grape-like irregular cluster grown by touching-neighbor packing
      rad <- runif(1, 0.095, 0.135) * scale_f
      n_c <- sample(7:12, 1)
      xs  <- cx; ys <- cy
      for (k in 2:n_c) {
        placed <- FALSE
        for (attempt in 1:25) {
          parent <- sample.int(length(xs), 1, prob = seq(length(xs), 1))
          a_try  <- runif(1, 0, 2 * pi)
          nx     <- xs[parent] + rad * runif(1, 1.48, 1.75) * cos(a_try)
          ny     <- ys[parent] + rad * runif(1, 1.48, 1.75) * sin(a_try)
          if (min(sqrt((xs - nx)^2 + (ys - ny)^2)) > rad * 1.12) {
            xs <- c(xs, nx); ys <- c(ys, ny)
            placed <- TRUE
            break
          }
        }
        if (!placed) {
          a_try <- runif(1, 0, 2 * pi)
          xs <- c(xs, cx + rad * 1.6 * cos(a_try))
          ys <- c(ys, cy + rad * 1.6 * sin(a_try))
        }
      }
      for (k in seq_along(xs)) {
        draw_coccus(xs[k], ys[k], rad * runif(1, 0.90, 1.08), col, focus)
      }
      
      # ===== BACILLI ARRANGEMENTS =====
    } else if (kind == "bacillus") {
      rad <- runif(1, 0.10, 0.155) * scale_f
      len <- runif(1, 0.36, 0.72) * scale_f
      draw_rod(cx, cy, len, rad, angle, col, focus,
               with_flagella = flagella && focus && (runif(1) < 0.45))
      
    } else if (kind == "diplobacilli") {
      rad  <- runif(1, 0.095, 0.14) * scale_f
      len  <- runif(1, 0.30, 0.54) * scale_f
      step <- (len + 2 * rad) * 0.93
      draw_rod(cx, cy, len, rad, angle, col, focus,
               with_flagella = flagella && focus && (runif(1) < 0.30))
      ang2 <- angle + rnorm(1, 0, 0.22)
      cx2  <- cx + step * cos(angle)
      cy2  <- cy + step * sin(angle)
      draw_rod(cx2, cy2, len * runif(1, 0.88, 1.08), rad, ang2, col, focus)
      
    } else if (kind == "streptobacilli") {
      rad <- runif(1, 0.085, 0.125) * scale_f
      len <- runif(1, 0.26, 0.44) * scale_f
      n_r <- sample(4:6, 1)
      px  <- cx; py <- cy; ang <- angle
      for (k in seq_len(n_r)) {
        cur_len <- len * runif(1, 0.88, 1.12)
        draw_rod(px, py, cur_len, rad, ang, col, focus)
        next_ang <- ang + rnorm(1, 0, 0.22)
        step     <- (cur_len + 2 * rad) * 0.92
        px       <- px + (step / 2) * (cos(ang) + cos(next_ang))
        py       <- py + (step / 2) * (sin(ang) + sin(next_ang))
        ang      <- next_ang
      }
      
    } else if (kind == "coccobacilli") {
      # Plump, very short oval rods (intermediate between coccus and bacillus)
      rad <- runif(1, 0.12, 0.165) * scale_f
      len <- runif(1, 0.08, 0.17) * scale_f
      draw_rod(cx, cy, len, rad, angle, col, focus)
      if (runif(1) < 0.35) {
        step <- (len + 2 * rad) * 0.94
        draw_rod(cx + step * cos(angle), cy + step * sin(angle),
                 len, rad, angle + rnorm(1, 0, 0.3), col, focus)
      }
      
    } else if (kind == "palisades") {
      # Picket-fence / stacked side-by-side rods with slight natural hinge & stagger
      rad   <- runif(1, 0.08, 0.115) * scale_f
      len   <- runif(1, 0.34, 0.56) * scale_f
      n_r   <- sample(4:7, 1)
      stack <- (seq_len(n_r) - (n_r + 1) / 2) * (rad * 2.15)
      for (k in seq_len(n_r)) {
        stagger <- rnorm(1, 0, len * 0.18)
        pt      <- rot_shift(stagger, stack[k], cx, cy, angle)
        tilt    <- angle + rnorm(1, 0, 0.14)
        draw_rod(pt$x, pt$y, len * runif(1, 0.85, 1.12), rad, tilt, col, focus)
      }
      
      # ===== SPIRAL ARRANGEMENTS =====
    } else if (kind == "vibrio") {
      # Comma-shaped curved rod with optional single polar flagellum
      rad   <- runif(1, 0.095, 0.135) * scale_f
      arc_r <- runif(1, 0.34, 0.50) * scale_f
      sweep <- runif(1, 1.35, 2.05)
      th    <- seq(-sweep / 2, sweep / 2, length.out = 22)
      lx    <- arc_r * cos(th); lx <- lx - mean(lx)
      ly    <- arc_r * sin(th); ly <- ly - mean(ly)
      pts   <- rot_shift(lx, ly, cx, cy, angle)
      a     <- grad_alpha(cx, cy)
      if (flagella && focus && runif(1) < 0.70) {
        out_ang <- atan2(pts$y[1] - pts$y[2], pts$x[1] - pts$x[2])
        draw_flagella(pts$x[1], pts$y[1], out_ang, rad,
                      t_len = runif(1, 0.55, 0.95) * scale_f,
                      col = col, focus = focus, alpha_scale = a, n_tails = 1)
      }
      paint_shape(make_ribbon_shape(pts$x, pts$y), rad, col, focus, a)
      
    } else if (kind == "spirilla") {
      # Rigid, medium-thick helical corkscrew with optional polar/bipolar flagella
      rad     <- runif(1, 0.055, 0.075) * scale_f
      L       <- runif(1, 1.05, 1.55) * scale_f
      n_coils <- runif(1, 1.8, 2.6)
      k_freq  <- 2 * pi * n_coils / L
      amp     <- min(runif(1, 0.10, 0.15) * scale_f, 0.56 / (rad * k_freq^2))
      u       <- seq(0, 1, length.out = 55)
      lx      <- (u - 0.5) * L
      ly      <- amp * sin(2 * pi * n_coils * u)
      pts     <- rot_shift(lx, ly, cx, cy, angle)
      a       <- grad_alpha(cx, cy)
      if (flagella && focus && runif(1) < 0.75) {
        n_end <- length(pts$x)
        ang1  <- atan2(pts$y[1] - pts$y[2], pts$x[1] - pts$x[2])
        ang2  <- atan2(pts$y[n_end] - pts$y[n_end - 1], pts$x[n_end] - pts$x[n_end - 1])
        draw_flagella(pts$x[1], pts$y[1], ang1, rad,
                      t_len = runif(1, 0.45, 0.85) * scale_f,
                      col = col, focus = focus, alpha_scale = a, n_tails = sample(1:3, 1))
        if (runif(1) < 0.65) {
          draw_flagella(pts$x[n_end], pts$y[n_end], ang2, rad,
                        t_len = runif(1, 0.45, 0.85) * scale_f,
                        col = col, focus = focus, alpha_scale = a, n_tails = sample(1:3, 1))
        }
      }
      paint_shape(make_ribbon_shape(pts$x, pts$y), rad, col, focus, a, rim_lwd = 0.9)
      
    } else if (kind == "spirochetes") {
      # Long, slender, flexible tightly coiled corkscrew (no external flagella)
      rad     <- runif(1, 0.026, 0.036) * scale_f
      L       <- runif(1, 1.45, 2.20) * scale_f
      n_coils <- runif(1, 5.0, 7.5)
      k_freq  <- 2 * pi * n_coils / L
      amp     <- min(runif(1, 0.045, 0.068) * scale_f, 0.54 / (rad * k_freq^2))
      bend    <- rnorm(1, 0, 0.16) * scale_f
      u       <- seq(0, 1, length.out = 95)
      lx      <- (u - 0.5) * L
      ly      <- amp * sin(2 * pi * n_coils * u) + bend * ((u - 0.5)^2 - 0.12)
      pts     <- rot_shift(lx, ly, cx, cy, angle)
      a       <- grad_alpha(cx, cy)
      paint_shape(make_ribbon_shape(pts$x, pts$y), rad, col, focus, a, rim_lwd = 0.7)
    }
  }
  
  # Helper: map distance fraction d (0 = dense edge, 1 = open edge) to canvas coords
  biased_xy <- function(d, along) {
    switch(dense_side,
           right  = c(W * (1 - d), H * along),
           left   = c(W * d,       H * along),
           bottom = c(W * along,   H * d),
           top    = c(W * along,   H * (1 - d)),
           none   = c(W * d,       H * along)
    )
  }
  
  # 1. Soft watercolor agar / media wash blooms
  theta <- seq(0, 2 * pi, length.out = 80)
  for (i in 1:18) {
    if (dense_side == "none") {
      bx <- runif(1, -1, W + 1); by <- runif(1, -1, H + 1)
    } else {
      bp <- biased_xy(runif(1)^1.6 * 0.72, runif(1, -0.05, 1.05))
      bx <- bp[1]; by <- bp[2]
    }
    rx  <- runif(1, 1.4, 3.6); ry <- runif(1, 1.2, 3.4)
    ph  <- runif(1, 0, 2 * pi)
    wob <- 1 + 0.14 * sin(3 * theta + ph) + 0.08 * cos(5 * theta - ph)
    polygon(
      bx + rx * wob * cos(theta),
      by + ry * wob * sin(theta),
      col = adjustcolor(cols[2], alpha.f = 0.075), border = NA
    )
  }
  
  # 2. Natural colony cluster centers anchored near dense_side
  n_colonies <- max(3, round(max(W, H) / 2.6))
  if (dense_side == "none") {
    col_x <- runif(n_colonies, 1.2, W - 1.2)
    col_y <- runif(n_colonies, 1.2, H - 1.2)
  } else {
    along_vals <- seq(0.14, 0.86, length.out = n_colonies) + rnorm(n_colonies, 0, 0.05)
    d_vals     <- runif(n_colonies, 0.04, 0.34)
    coords     <- mapply(biased_xy, d_vals, pmax(0.05, pmin(0.95, along_vals)))
    col_x      <- coords[1, ]; col_y <- coords[2, ]
  }
  
  sample_pos <- function() {
    if (dense_side == "none") {
      if (runif(1) < 0.70) {
        k <- sample.int(n_colonies, 1)
        c(rnorm(1, col_x[k], 1.7), rnorm(1, col_y[k], 1.7))
      } else {
        c(runif(1, 0.3, W - 0.3), runif(1, 0.3, H - 0.3))
      }
    } else if (runif(1) < 0.68) {
      k   <- sample.int(n_colonies, 1)
      sdx <- if (dense_side %in% c("right", "left")) 1.25 else 1.65
      sdy <- if (dense_side %in% c("top", "bottom")) 1.05 else 1.45
      c(rnorm(1, col_x[k], sdx), rnorm(1, col_y[k], sdy))
    } else {
      biased_xy(runif(1)^fade_power, runif(1, 0.03, 0.97))
    }
  }
  
  pick_kind <- function() active_morphs[sample.int(length(active_morphs), 1)]
  
  # 3. Out-of-focus deeper focal plane
  n_bg <- max(8, round(n_cells * 0.40))
  for (i in seq_len(n_bg)) {
    p <- sample_pos()
    spawn_organism(p[1], p[2], kind = pick_kind(), focus = FALSE)
  }
  
  # 4. In-focus bacterial population
  for (i in seq_len(n_cells)) {
    p <- sample_pos()
    spawn_organism(p[1], p[2], kind = pick_kind(), focus = TRUE)
  }
  
  # 5. Soft feathered paper veil over the open text side
  if (dense_side != "none") {
    s_seq <- seq(0, 1, length.out = 120)
    for (i in 1:20) {
      reach <- runif(1, 0.16, 0.56)
      freq  <- runif(1, 1.5, 3.5)
      phase <- runif(1, 0, 2 * pi)
      wave  <- 0.025 * sin(s_seq * freq * 2 * pi + phase)
      if (dense_side == "right") {
        edge_x <- W * (reach + wave)
        polygon(c(0, edge_x, 0), c(0, s_seq * H, H),
                col = adjustcolor(cols[1], alpha.f = 0.05), border = NA)
      } else if (dense_side == "left") {
        edge_x <- W * (1 - reach - wave)
        polygon(c(W, edge_x, W), c(0, s_seq * H, H),
                col = adjustcolor(cols[1], alpha.f = 0.05), border = NA)
      } else if (dense_side == "top") {
        edge_y <- H * (reach + wave)
        polygon(c(0, s_seq * W, W), c(0, edge_y, 0),
                col = adjustcolor(cols[1], alpha.f = 0.05), border = NA)
      } else if (dense_side == "bottom") {
        edge_y <- H * (1 - reach - wave)
        polygon(c(0, s_seq * W, W), c(H, edge_y, H),
                col = adjustcolor(cols[1], alpha.f = 0.05), border = NA)
      }
    }
  }
  
  # 6. Subtle cold-press paper grain
  n_grain <- round(600 * H)
  points(
    runif(n_grain, 0, W), runif(n_grain, 0, H),
    pch = 16, cex = runif(n_grain, 0.1, 0.35),
    col = adjustcolor("#8B7E74", alpha.f = 0.04)
  )
}

# --- Examples ---

# Diverse full population fading from the right edge (great for intro/title slides)
#watercolor_bacteria(seed = 42, palette = "agar_teal", n_cells = 45,
#                    morph = "all", dense_side = "right")
#watercolor_bacteria(seed = 42, palette = "darkfield", n_cells = 45,
#                    morph = "all", dense_side = "right")
#watercolor_bacteria(seed = 42, palette = "gram_stain", n_cells = 45,
#                    morph = "all", dense_side = "right")
#watercolor_bacteria(seed = 42, palette = "petri_moss", n_cells = 45,
#                    morph = "all", dense_side = "right")
#
## Spiral-only slide (vibrio, spirilla, spirochetes) in dark mode
#watercolor_bacteria(seed = 11, palette = "darkfield", n_cells = 40,
#                    morph = "spiral", dense_side = "right")
#
## Specific arrangement slide (e.g., Staphylococcus + Palisades)
#watercolor_bacteria(seed = 7, palette = "gram_stain", n_cells = 28,
#                    morph = c("staphylococci", "palisades"), dense_side = "bottom")

landscape_palettes <- list(
  misty_blue = c("#F7F3EB", "#C9DBE0", "#9AB7C7", "#64889E", "#385770", "#1C2F40"),
  sunset     = c("#FAF0E6", "#F2BC9B", "#D98A70", "#9E5863", "#5A3A50", "#271F30"),
  forest     = c("#F4F3EC", "#D2E0D6", "#93B39B", "#587D64", "#314F3D", "#192B21"),
  dusk       = c("#F6F2F4", "#D8C6D4", "#A98FA8", "#745D7B", "#453752", "#221A2B")
)

resolve_palette <- function(palette) {
  if (is.null(palette)) return(landscape_palettes[[1]])
  if (length(palette) == 1 && palette %in% names(landscape_palettes)) {
    return(landscape_palettes[[palette]])
  }
  palette
}

make_watercolor_bacteria_slide_bg <- function(name,
			  seed = 1,
                          palette = "agar_teal",
                          n_cells = 45,
                          morph = "all",
                          flagella = TRUE,
                          dense_side = "none",
                          fade_power = 2.2,
                          width = 900,
                          height = 1200,
                          res = 150,
                          out_dir = "img",
                          overwrite = FALSE) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  cols <- resolve_palette(palette)
  path <- file.path(out_dir, paste0(name, ".png"))

  if (!file.exists(path) || overwrite) {
    png(path, width = width, height = height, res = res)
    on.exit(dev.off(), add = TRUE)
    watercolor_bacteria(
      seed    = seed,
      palette = cols,
      n_cells = n_cells,
      morph = morph,
      flagella = flagella,
      dense_side = dense_side,
      fade_power = fade_power
    )
  }

  path
}

# Returns the paper hex color (color [1]) so the text half blends seamlessly
paper_color <- function(palette = "misty_blue") {
  resolve_palette(palette)[1]
}

# Batch helper: generate multiple slide backgrounds from one list of specs
make_watercolor_bacteria_deck_bgs <- function(specs, out_dir = "img", overwrite = FALSE) {
  vapply(names(specs), function(nm) {
    args <- c(list(name = nm, out_dir = out_dir, overwrite = overwrite), specs[[nm]])
    do.call(make_watercolor_bacteria_slide_bg, args)
  }, character(1))
}
