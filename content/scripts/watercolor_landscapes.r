watercolor_landscape <- function(seed = NULL,
                                 palette = NULL,
                                 trees = TRUE,
                                 birds = TRUE,
                                 lake = TRUE) {
  if (!is.null(seed)) set.seed(seed)
  
  # Each palette: [1] paper/mist, [2] sky, [3..6] mountain layers (back to front)
  palettes <- list(
    misty_blue = c("#F7F3EB", "#C9DBE0", "#9AB7C7", "#64889E", "#385770", "#1C2F40"),
    sunset     = c("#FAF0E6", "#F2BC9B", "#D98A70", "#9E5863", "#5A3A50", "#271F30"),
    forest     = c("#F4F3EC", "#D2E0D6", "#93B39B", "#587D64", "#314F3D", "#192B21")
  )
  cols <- if (is.null(palette)) sample(palettes, 1)[[1]] else palette
  
  # Ridged fractal-like wave: sharper peaks, softer valleys
  make_ridge <- function(x, base_y, amp, ridged = TRUE) {
    y <- rep(base_y, length(x))
    for (k in 1:6) {
      freq  <- k * runif(1, 0.75, 1.45)
      phase <- runif(1, 0, 2 * pi)
      wave  <- sin(x * freq + phase)
      if (ridged && k <= 4) {
        peak <- 1.27 - 2 * abs(sin(x * freq * 0.5 + phase))
        wave <- 0.55 * wave + 0.45 * peak
      }
      y <- y + (amp / (k^1.15)) * wave
    }
    y
  }
  
  old_par <- par(mar = c(0, 0, 0, 0), bg = cols[1])
  on.exit(par(old_par), add = TRUE)
  
  plot.new()
  plot.window(xlim = c(0, 10), ylim = c(0, 6), xaxs = "i", yaxs = "i")
  
  pin     <- par("pin")
  aspect  <- (6 / 10) * (pin[1] / pin[2])
  x       <- seq(0, 10, length.out = 450)
  water_y <- if (lake) 2.0 else 0
  
  # Helper: painted evergreen silhouette (set flip = TRUE for water reflection)
  draw_pine <- function(tx, ty, h, col, alpha_scale = 1,
                        flip = FALSE, y_clip = Inf) {
    dir <- if (flip) -1 else 1
    w   <- (h * 0.26) / aspect
    segments(
      tx, min(y_clip, ty - dir * h * 0.15),
      tx, min(y_clip, ty + dir * h * 0.85),
      col = adjustcolor(col, alpha.f = 0.75 * alpha_scale),
      lwd = max(0.5, h * 3)
    )
    n_tiers <- 5
    for (pass in 1:2) {
      jitter_x <- rnorm(1, 0, w * (if (flip) 0.10 else 0.04))
      alpha_v  <- (if (pass == 1) 0.72 else 0.38) * alpha_scale
      for (tier in seq_len(n_tiers)) {
        frac   <- (tier - 1) / n_tiers
        y_bot  <- ty + dir * h * (0.05 + frac * 0.72)
        y_top  <- y_bot + dir * h * (0.36 - frac * 0.14)
        half_w <- w * (1 - frac * 0.72) * runif(1, 0.88, 1.12)
        px <- c(tx - half_w, tx + jitter_x, tx + half_w, tx)
        py <- c(y_bot - dir * h * 0.03, y_top,
                y_bot - dir * h * 0.03, y_bot + dir * h * 0.05)
        if (flip) py <- pmin(y_clip, py)
        polygon(px, py, col = adjustcolor(col, alpha.f = alpha_v), border = NA)
      }
    }
  }
  
  # Helper: delicate curved bird silhouette rotated cleanly for aspect ratio
  draw_bird <- function(bx, by, size, tilt, col, alpha = 0.75) {
    u  <- seq(-1, 1, length.out = 25)
    wx <- u * size
    wy <- (sin(abs(u) * pi) * 0.35 - abs(u) * 0.12) * size * aspect
    dx <- wx * cos(tilt) - (wy / aspect) * sin(tilt)
    dy <- (wx * sin(tilt) + (wy / aspect) * cos(tilt)) * aspect
    lines(
      bx + dx, by + dy,
      col = adjustcolor(col, alpha.f = alpha),
      lwd = max(0.8, size * 6.5), lend = "round"
    )
  }
  
  # 1. Sky wash
  for (i in 1:24) {
    sky_edge <- make_ridge(
      x, base_y = runif(1, if (lake) 3.4 else 2.8, 5.5), amp = 0.12, ridged = FALSE
    )
    polygon(
      c(x, rev(x)), c(sky_edge, rep(6.2, length(x))),
      col = adjustcolor(cols[2], alpha.f = 0.05), border = NA
    )
  }
  
  # 2. Soft watercolor sun / moon
  sun_x <- runif(1, 2, 8)
  sun_y <- runif(1, if (lake) 4.4 else 4.1, 5.4)
  theta <- seq(0, 2 * pi, length.out = 100)
  for (i in 1:15) {
    r <- runif(1, 0.35, 0.50)
    polygon(
      sun_x + r * cos(theta) + rnorm(1, 0, 0.015),
      sun_y + r * aspect * sin(theta) + rnorm(1, 0, 0.015),
      col = adjustcolor("#FFFDF7", alpha.f = 0.08), border = NA
    )
  }
  
  # 3. Crisp layered mountains + optional trees (stored for reflection)
  n_layers     <- length(cols) - 2
  base_ys      <- if (lake) seq(4.0, 2.45, length.out = n_layers) else seq(3.6, 1.44, length.out = n_layers)
  amps         <- if (lake) seq(0.62, 0.26, length.out = n_layers) else seq(0.72, 0.39, length.out = n_layers)
  max_ridge    <- rep(water_y, length(x))
  ridges       <- vector("list", n_layers)
  tree_records <- list()
  
  for (layer in seq_len(n_layers)) {
    ridge <- make_ridge(x, base_ys[layer], amps[layer], ridged = TRUE)
    if (lake) ridge <- pmax(water_y + (if (layer == n_layers) 0.03 else 0), ridge)
    ridges[[layer]] <- ridge
    max_ridge       <- pmax(max_ridge, ridge)
    col_layer       <- cols[layer + 2]
    
    # Sharp base silhouette defines the crisp skyline
    polygon(
      c(0, x, 10), c(water_y, ridge, water_y),
      col = adjustcolor(col_layer, alpha.f = 0.34), border = NA
    )
    
    # Interior watercolor washes clipped below the ridge line
    for (wash in 1:22) {
      offset <- abs(rnorm(1, 0, 0.16))
      wobble <- make_ridge(x, base_y = -offset, amp = 0.08, ridged = FALSE)
      wash_y <- pmin(ridge, pmax(water_y, ridge + wobble))
      polygon(
        c(0, x, 10), c(water_y, wash_y, water_y),
        col = adjustcolor(col_layer, alpha.f = 0.055), border = NA
      )
    }
    
    # Subtle dark pigment edge along the ridge crest
    lines(x, ridge, col = adjustcolor(col_layer, alpha.f = 0.55), lwd = 1.1)
    
    # Optional pines on midground and foreground ridges
    if (trees && layer >= max(1, n_layers - 1)) {
      is_front  <- (layer == n_layers)
      n_groves  <- if (is_front) 3 else 2
      per_grove <- if (is_front) 14 else 10
      centers   <- runif(n_groves, 0.8, 9.2)
      tree_x    <- unlist(lapply(centers, function(c0) rnorm(per_grove, c0, 0.65)))
      tree_x    <- tree_x[tree_x > 0.1 & tree_x < 9.9]
      
      for (tx in tree_x) {
        ty <- approx(x, ridge, xout = tx, rule = 2)$y
        if (ty > water_y + 0.04) {
          h <- if (is_front) runif(1, 0.25, 0.50) else runif(1, 0.13, 0.23)
          a <- if (is_front) 1 else 0.7
          draw_pine(tx, ty, h, col_layer, alpha_scale = a)
          tree_records[[length(tree_records) + 1]] <- list(
            tx = tx, ty = ty, h = h, col = col_layer, alpha_scale = a
          )
        }
      }
    }
    
    # Soft valley mist behind the next foreground ridge
    if (layer < n_layers) {
      mist_base <- base_ys[layer] - (if (lake) 0.40 else 0.52)
      for (m in 1:7) {
        mist <- pmax(water_y, make_ridge(x, base_y = mist_base, amp = 0.11, ridged = FALSE))
        polygon(
          c(0, x, 10), c(water_y, mist, water_y),
          col = adjustcolor(cols[1], alpha.f = 0.08), border = NA
        )
      }
    }
  }
  
  # 4. Shimmering lake reflection along the bottom third (y = 0..2)
  if (lake) {
    squash <- 0.76 # Slight vertical foreshortening for natural perspective
    
    # Clean paper base + deepening sky/water wash toward the foreground edge
    rect(0, 0, 10, water_y, col = cols[1], border = NA)
    for (i in 1:22) {
      rect(0, 0, 10, runif(1, 0.25, water_y),
           col = adjustcolor(cols[2], alpha.f = 0.05), border = NA)
    }
    for (i in 1:10) {
      rect(0, 0, 10, runif(1, 0.1, water_y * 0.65),
           col = adjustcolor(cols[3], alpha.f = 0.035), border = NA)
    }
    
    # Soft, rippled mountain reflections (back to front)
    for (layer in seq_len(n_layers)) {
      col_layer <- cols[layer + 2]
      ref_y     <- water_y - (ridges[[layer]] - water_y) * squash
      
      for (wash in 1:16) {
        phase    <- runif(1, 0, 2 * pi)
        ripple_x <- pmax(0, pmin(10, x + sin(seq(0, 14, length.out = length(x)) + phase) * 0.05))
        wobble_y <- make_ridge(x, base_y = rnorm(1, 0, 0.03), amp = 0.045, ridged = FALSE)
        wy       <- pmax(0, pmin(water_y, ref_y + wobble_y))
        polygon(
          c(0, ripple_x, 10), c(water_y, wy, water_y),
          col = adjustcolor(col_layer, alpha.f = 0.045), border = NA
        )
      }
    }
    
    # Dissolved reflections of the shoreline pines
    if (trees && length(tree_records) > 0) {
      for (tr in tree_records) {
        ref_ty <- water_y - (tr$ty - water_y) * squash
        if (ref_ty > 0.05) {
          draw_pine(
            tr$tx + rnorm(1, 0, 0.02), ref_ty,
            tr$h * squash, tr$col,
            alpha_scale = tr$alpha_scale * 0.42,
            flip = TRUE, y_clip = water_y
          )
        }
      }
    }
    
    # Shimmering sun-path glints fanning wider toward the viewer
    for (i in 1:50) {
      d    <- runif(1, 0.02, 0.96) # 0 = shoreline, 1 = bottom foreground
      ry   <- water_y * (1 - d)
      half <- (0.12 + 0.52 * d^1.2) * runif(1, 0.5, 1.35)
      rx   <- sun_x + rnorm(1, 0, 0.07 + 0.26 * d)
      segments(
        rx - half, ry, rx + half, ry,
        col = adjustcolor("#FFFDF7", alpha.f = runif(1, 0.14, 0.36) * (1 - 0.35 * d)),
        lwd = 0.7 + 2.2 * d, lend = "round"
      )
    }
    
    # Perspective-scaled horizontal lake ripples across the surface
    for (i in 1:115) {
      d        <- runif(1, 0.01, 0.98)
      ry       <- water_y * (1 - d)
      rx       <- runif(1, 0, 10)
      half     <- (0.08 + 0.44 * d^1.3) * runif(1, 0.5, 1.4)
      is_light <- runif(1) < 0.62
      rcol     <- if (is_light) cols[1] else tail(cols, 1)
      ralpha   <- if (is_light) runif(1, 0.10, 0.28) else runif(1, 0.05, 0.14)
      segments(
        rx - half, ry, rx + half, ry,
        col = adjustcolor(rcol, alpha.f = ralpha),
        lwd = 0.45 + 1.4 * d, lend = "round"
      )
    }
    
    # Crisp shoreline highlight + subtle dark contact edge
    lines(x, rep(water_y, length(x)) + rnorm(length(x), 0, 0.004),
          col = adjustcolor(cols[1], alpha.f = 0.60), lwd = 1.4)
    lines(x, rep(water_y - 0.015, length(x)) + rnorm(length(x), 0, 0.004),
          col = adjustcolor(tail(cols, 1), alpha.f = 0.24), lwd = 0.9)
  }
  
  # 5. Optional flock of birds placed in open sky above the peaks
  if (birds) {
    flock_x   <- runif(1, 1.8, 8.2)
    sky_floor <- approx(x, max_ridge, xout = flock_x, rule = 2)$y + 0.30
    flock_y   <- runif(1, min(sky_floor, 5.25), 5.60)
    n_birds   <- sample(5:9, 1)
    drift     <- runif(1, -0.25, 0.25)
    
    for (b in seq_len(n_birds)) {
      dx   <- rnorm(1, 0, 0.75)
      bx   <- max(0.3, min(9.7, flock_x + dx))
      by   <- max(approx(x, max_ridge, xout = bx, rule = 2)$y + 0.18,
                  min(5.78, flock_y + dx * drift + rnorm(1, 0, 0.18)))
      size <- runif(1, 0.09, 0.20)
      tilt <- runif(1, -0.22, 0.22)
      draw_bird(bx, by, size, tilt, col = tail(cols, 1), alpha = runif(1, 0.55, 0.85))
    }
  }
  
  # 6. Subtle cold-press paper grain
  n_grain <- 4000
  points(
    runif(n_grain, 0, 10), runif(n_grain, 0, 6),
    pch = 16, cex = runif(n_grain, 0.1, 0.35),
    col = adjustcolor("#8B7E74", alpha.f = 0.04)
  )
}

# Examples:
#watercolor_landscape(seed = 42)        # Full scene with lake reflection
#watercolor_landscape(seed = 42, trees = FALSE, birds = TRUE) # Minimal peaks + birds only
#watercolor_landscape(seed = 12, trees = TRUE, birds = FALSE) # Forested ridges, clear sky
#watercolor_landscape(seed = 19, palette = NULL, birds = TRUE) # Random palette + lake
#watercolor_landscape(seed = 42, lake = FALSE)                # Original land-only composition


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

# Generates one slide background PNG (cached on disk) and returns its path
make_watercolor_landscape_slide_bg <- function(name,
                          seed = 1,
                          palette = "misty_blue",
                          trees = TRUE,
                          birds = TRUE,
                          lake = TRUE,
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
    watercolor_landscape(
      seed    = seed,
      palette = cols,
      trees   = trees,
      birds   = birds,
      lake    = lake
    )
  }

  path
}

# Returns the paper hex color (color [1]) so the text half blends seamlessly
paper_color <- function(palette = "misty_blue") {
  resolve_palette(palette)[1]
}

# Batch helper: generate multiple slide backgrounds from one list of specs
make_watercolor_landscape_deck_bgs <- function(specs, out_dir = "img", overwrite = FALSE) {
  vapply(names(specs), function(nm) {
    args <- c(list(name = nm, out_dir = out_dir, overwrite = overwrite), specs[[nm]])
    do.call(make_watercolor_landscape_slide_bg, args)
  }, character(1))
}
