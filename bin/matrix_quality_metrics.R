#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(readr)
    library(stringr)
    library(tibble)
    library(dplyr)
    library(tidyr)
    library(purrr)
    library(ggplot2)
    library(patchwork)
    library(ggseqlogo)
    library(universalmotif)
    library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 6) {
    stop(
        paste(
            "Usage: matrix_quality_metrics.R",
            "<dataset> <matrix_quality_dir> <logos_dir> <top_motifs_dir>",
            "<curation_table> <output_dir> [published_logos_dir]"
        ),
        call. = FALSE
    )
}

dataset <- args[1]
results_dir <- sub("/+$", "", args[2])
logos_dir <- args[3]
top_motifs_dir <- args[4]
curation_table_file <- args[5]
output_dir <- args[6]
published_logos_dir <- if (length(args) >= 7 && nzchar(args[7])) {
    args[7]
} else {
    logos_dir
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

curation_available <- nzchar(curation_table_file) &&
    !(tolower(curation_table_file) %in% c("na", "none"))
if (curation_available) {
    if (!file.exists(curation_table_file)) {
        stop(
            sprintf("Curation table not found: %s", curation_table_file),
            call. = FALSE
        )
    }
    curation_motifs <- read_csv(curation_table_file, show_col_types = FALSE) |>
        pull(curation_id)
} else {
    curation_motifs <- character(0)
}

top_motif_files <- list.files(
    top_motifs_dir,
    pattern = "\\.ft$",
    recursive = TRUE,
    full.names = TRUE
)
centrimo_selected_motifs <- unique(
    paste(dataset, str_remove(basename(top_motif_files), "\\.ft$"), sep = "-")
)

calc_discrete_auc <- function(x, y) {
    ord <- order(x)
    x <- x[ord]
    y <- y[ord]
    sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}

gen_logo <- function(pfm) {
    motif <- universalmotif::read_jaspar(pfm)
    mat <- motif@motif
    colnames(mat) <- NULL

    logo <- ggseqlogo(mat)
    return(logo)
}

curve_names <- c("peaks", "peaks_10perm", "biasAway", "biasAway_10perm")

comparison_files <- list.files(
    results_dir,
    pattern = "mq_out_score_distrib_compa\\.tab$",
    recursive = TRUE,
    full.names = TRUE
)

auc_vs_theoretical <- comparison_files |>
    map(function(tab_file) {
        rel_path <- str_remove(tab_file, fixed(paste0(results_dir, "/")))
        path_parts <- str_split(rel_path, "/", simplify = TRUE)
        dataset_part <- path_parts[1]
        motif_id <- path_parts[2]
        analysis <- path_parts[3]

        report_dist <- read_table(
            tab_file,
            na = c("<NULL>"),
            show_col_types = FALSE
        ) |>
            rename(Ws = 1) |>
            rename(biasAway = background, biasAway_10perm = background_10perm)

        nwd_file <- list.files(
            dirname(tab_file),
            pattern = "_compare-scores\\.tab$",
            full.names = TRUE
        )
        max_nwd_info <- function(x_vals, nwd_vals) {
            if (all(is.na(nwd_vals))) {
                return(list(val = NA_real_, at_x = NA_real_))
            }
            idx <- which.max(nwd_vals)
            list(val = nwd_vals[idx], at_x = x_vals[idx])
        }

        nwd_dist <- read_table(
            nwd_file[1],
            na = c("<NULL>"),
            show_col_types = FALSE
        ) |>
            rename(X_val = 1) |>
            rename_with(~ "Peaks_NWD", contains("peaks")) |>
            rename_with(~ "BiasAway_NWD", contains("background"))

        peaks_info <- max_nwd_info(nwd_dist$X_val, nwd_dist$Peaks_NWD)
        biasaway_info <- max_nwd_info(nwd_dist$X_val, nwd_dist$BiasAway_NWD)

        max_nwd <- tibble(
            curve = c("peaks", "biasAway"),
            MaxNWD = c(peaks_info$val, biasaway_info$val),
            MaxNWD_at = c(peaks_info$at_x, biasaway_info$at_x)
        )

        motif_name <- paste(dataset_part, motif_id, sep = "-")
        jaspar_read_file <- file.path(
            logos_dir,
            paste0(motif_name, ".jaspar")
        )
        jaspar_read_path <- if_else(
            file.exists(jaspar_read_file),
            jaspar_read_file,
            NA_character_
        )
        jaspar_path <- if_else(
            !is.na(jaspar_read_path),
            file.path(published_logos_dir, paste0(motif_name, ".jaspar")),
            NA_character_
        )

        ws_range <- range(report_dist$Ws, na.rm = TRUE)
        ws_range_label <- ws_range[2] - ws_range[1]

        overfit_cols <- c("theor", "matrix_sites_cv_5-fold", "matrix_sites")
        if (all(overfit_cols %in% names(report_dist))) {
            overfit_dist <- report_dist |>
                select(all_of(overfit_cols)) |>
                drop_na() |>
                mutate(theor_log10 = log10(theor))
            auc_full <- calc_discrete_auc(
                x = overfit_dist$theor_log10,
                y = overfit_dist$matrix_sites
            )
            auc_cv <- calc_discrete_auc(
                x = overfit_dist$theor_log10,
                y = overfit_dist$`matrix_sites_cv_5-fold`
            )
            overfitting_delta_auc <- auc_full - auc_cv
            FC_overfitting <- 10^overfitting_delta_auc
        } else {
            overfitting_delta_auc <- NA_real_
            FC_overfitting <- NA_real_
        }

        map(curve_names, function(curve) {
            keep <- !is.na(report_dist$Ws) &
                !is.na(report_dist$theor) &
                !is.na(report_dist[[curve]]) &
                report_dist$theor > 0 &
                report_dist[[curve]] > 0
            delta_auc <-
                calc_discrete_auc(
                    report_dist$Ws[keep],
                    log10(report_dist[[curve]][keep])
                ) -
                calc_discrete_auc(
                    report_dist$Ws[keep],
                    log10(report_dist$theor[keep])
                )
            tibble(
                motif = motif_name,
                is_trimmed = analysis == "trimmed",
                curve = curve,
                Ws_range = ws_range_label,
                delta_auc = delta_auc,
                overfitting_delta_auc = overfitting_delta_auc,
                FC_overfitting = FC_overfitting,
                jaspar_path = jaspar_path,
                jaspar_read_path = jaspar_read_path
            )
        }) |>
            list_rbind() |>
            left_join(max_nwd, by = "curve")
    }) |>
    list_rbind()

auc_vs_theoretical <- auc_vs_theoretical |>
    mutate(
        logo = map(
            seq_len(n()),
            ~ if (!is.na(jaspar_read_path[.x])) {
                gen_logo(jaspar_read_path[.x])
            } else {
                NULL
            }
        ),
        FC_enrichment = 10^(delta_auc / Ws_range),
        is_centrimo_selected = motif %in% centrimo_selected_motifs,
        is_curation_selected = if (curation_available) {
            is_trimmed & motif %in% curation_motifs
        } else {
            rep(NA, n())
        }
    )

for (analysis in c("trimmed", "untrimmed")) {
    analysis_dir <- file.path(output_dir, analysis)
    dir.create(analysis_dir, recursive = TRUE, showWarnings = FALSE)
    analysis_is_trimmed <- analysis == "trimmed"
    analysis_data <- auc_vs_theoretical |>
        filter(is_trimmed == analysis_is_trimmed)

    table_export <- analysis_data |>
        transmute(
            Motif = motif,
            is_trimmed = is_trimmed,
            is_centrimo_selected = is_centrimo_selected,
            is_curation_selected = is_curation_selected,
            curve = curve,
            Ws_range = Ws_range,
            delta_auc = delta_auc,
            FC_enrichment = FC_enrichment,
            overfitting_delta_auc = overfitting_delta_auc,
            FC_overfitting = FC_overfitting,
            MaxNWD = MaxNWD,
            jaspar_path = jaspar_path
        )

    write_tsv(
        table_export,
        file.path(
            analysis_dir,
            paste0(dataset, "_", analysis, "_matrix_quality.tsv")
        )
    )

    motifs_heatmap <- analysis_data |>
        filter(startsWith(motif, paste0(dataset, "-"))) |>
        mutate(
            curve = factor(
                curve,
                levels = c("peaks", "peaks_10perm", "biasAway", "biasAway_10perm")
            ),
            motif = factor(motif, levels = rev(sort(unique(motif))))
        )

heatmap_plot <- function(
    auc_metric,
    midpoint = 0,
    log_scale = FALSE,
    plot_title = "AUC diff",
    fill_label = "delta-AUC",
    label_fmt = "%+.2f"
) {
    raw_vals <- motifs_heatmap |> pull({{ auc_metric }})

    make_breaks <- function(lower, mid, upper) {
        interior <- pretty(c(lower, upper), n = 4)
        span <- upper - lower
        interior <- interior[
            abs(interior - lower) > span * 0.12 &
                abs(interior - upper) > span * 0.12
        ]
        sort(unique(c(lower, mid, interior, upper)))
    }

    if (log_scale) {
        upper_lim <- ceiling(max(raw_vals, na.rm = TRUE))
        lims <- c(0, upper_lim)
        breaks_vec <- make_breaks(0, midpoint, upper_lim)

        fill_scale <- scale_fill_gradientn(
            colours = c("#2166ac", "#f7f7f7", "#b2182b"),
            values = rescale(c(0, midpoint, upper_lim)),
            limits = lims,
            breaks = breaks_vec,
            labels = function(x) sprintf("%.1f", x)
        )
        is_dark_tile <- raw_vals > (midpoint + (upper_lim - midpoint) * 0.55) |
            raw_vals < (midpoint * 0.45)
    } else {
        lower_lim <- floor(min(raw_vals, na.rm = TRUE))
        upper_lim <- ceiling(max(raw_vals, na.rm = TRUE))
        lims <- c(lower_lim, upper_lim)
        breaks_vec <- make_breaks(lower_lim, midpoint, upper_lim)

        fill_scale <- scale_fill_gradientn(
            colours = c("#2166ac", "#f7f7f7", "#b2182b"),
            values = rescale(c(lower_lim, midpoint, upper_lim)),
            limits = lims,
            breaks = breaks_vec
        )
        is_dark_tile <- (raw_vals - midpoint) >
            (upper_lim - midpoint) * 0.55 |
            (midpoint - raw_vals) > (midpoint - lower_lim) * 0.55
    }

    p1 <- ggplot(
        motifs_heatmap,
        aes(x = curve, y = motif, fill = {{ auc_metric }})
    ) +
        geom_tile(color = "white", linewidth = 0.6) +
        geom_text(
            aes(
                label = sprintf(label_fmt, {{ auc_metric }}),
                color = is_dark_tile
            ),
            size = 3.5,
            show.legend = FALSE
        ) +
        fill_scale +
        scale_color_manual(values = c("FALSE" = "black", "TRUE" = "white")) +
        labs(
            title = plot_title,
            x = NULL,
            y = NULL,
            fill = fill_label
        ) +
        theme_minimal() +
        theme(
            axis.text.x = element_text(angle = 35, hjust = 1),
            axis.text.y = element_blank(),
            panel.grid = element_blank()
        )

    motif_order_top_down <- rev(levels(motifs_heatmap$motif))

    logos_ordered <- motifs_heatmap |>
        distinct(motif, .keep_all = TRUE) |>
        arrange(match(motif, motif_order_top_down))

    clean_logos <- map(logos_ordered$logo, function(p) {
        if (is.null(p)) {
            plot_spacer()
        } else {
            p +
                theme_void() +
                theme(
                    aspect.ratio = NULL,
                    legend.position = "none",
                    plot.margin = margin(t = 2, r = 1, b = 2, l = 1)
                )
        }
    })

    p_logos <- wrap_plots(clean_logos, ncol = 1)

    logos_ordered <- logos_ordered |>
        mutate(
            is_top_centrality = is_centrimo_selected,
            is_selected_curation =
                !is.na(is_curation_selected) & is_curation_selected
        )

    p_labels <- ggplot(
        logos_ordered,
        aes(
            x = 1,
            y = factor(motif, levels = levels(motifs_heatmap$motif))
        )
    ) +
        geom_text(
            data = filter(
                logos_ordered,
                !is_top_centrality & !is_selected_curation
            ),
            aes(label = motif),
            hjust = 1,
            size = 3.5,
            color = "grey20"
        ) +
        geom_text(
            data = filter(
                logos_ordered,
                is_top_centrality & !is_selected_curation
            ),
            aes(label = motif),
            hjust = 1,
            size = 3.5,
            color = "grey20",
            fontface = "bold"
        ) +
        geom_text(
            data = filter(logos_ordered, is_selected_curation),
            aes(label = motif),
            hjust = 1,
            size = 3.5,
            color = "#b2182b",
            fontface = "bold"
        ) +
        scale_y_discrete(
            limits = levels(motifs_heatmap$motif),
            drop = FALSE
        ) +
        scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
        coord_cartesian(clip = "off") +
        theme_void() +
        theme(plot.margin = margin(r = 6, l = 10))

    motifs_overfit <- analysis_data |>
        filter(startsWith(motif, paste0(dataset, "-"))) |>
        select(motif, FC_overfitting) |>
        distinct() |>
        mutate(motif = factor(motif, levels = levels(motifs_heatmap$motif)))

    p3 <- ggplot(motifs_overfit, aes(x = FC_overfitting, y = motif)) +
        geom_col(
            data = ~ filter(.x, !is.na(FC_overfitting)),
            fill = "#e8a0a0",
            width = 0.72
        ) +
        geom_text(
            data = ~ filter(.x, is.na(FC_overfitting)),
            aes(x = 0.05, label = "NA"),
            hjust = 0,
            size = 3.5,
            color = "grey45",
            fontface = "italic"
        ) +
        geom_vline(
            xintercept = 0,
            linetype = "dashed",
            color = "grey40",
            linewidth = 0.4
        ) +
        scale_y_discrete(drop = FALSE, expand = expansion(add = 0.6)) +
        scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
        labs(title = "Mean Fold Overfitting", x = NULL, y = NULL) +
        theme_minimal() +
        theme(
            axis.text.y = element_blank(),
            panel.grid.major.y = element_blank(),
            panel.grid.minor = element_blank()
        )

    fmt_sci_short <- function(x) {
        sub("e([+-])0+(\\d+)", "e\\1\\2", sprintf("%.0e", x))
    }

    motifs_NWD <- analysis_data |>
        filter(
            startsWith(motif, paste0(dataset, "-")),
            curve %in% c("peaks", "biasAway")
        ) |>
        mutate(
            curve = factor(curve, levels = c("peaks", "biasAway")),
            motif = factor(motif, levels = levels(motifs_heatmap$motif)),
            tile_label = ifelse(
                is.na(MaxNWD),
                "NA",
                paste0(sprintf("%.2f", MaxNWD), "\n", fmt_sci_short(MaxNWD_at))
            )
        )
    max_nwd <- max(abs(motifs_NWD$MaxNWD), na.rm = TRUE)

    p2 <- ggplot(
        motifs_NWD,
        aes(x = curve, y = motif, fill = MaxNWD)
    ) +
        geom_tile(color = "white", linewidth = 0.6) +
        geom_text(
            aes(
                label = tile_label,
                color = abs(MaxNWD) > max_nwd * 0.55
            ),
            size = 3.1,
            lineheight = 0.85,
            show.legend = FALSE
        ) +
        scale_fill_gradient2(
            low = "#2166ac",
            mid = "#f7f7f7",
            high = "#b2182b",
            midpoint = 0,
            limits = c(-max_nwd, max_nwd)
        ) +
        scale_color_manual(values = c("FALSE" = "black", "TRUE" = "white")) +
        labs(title = "MaxNWD", x = NULL, y = NULL, fill = "MaxNWD") +
        theme_minimal() +
        theme(
            axis.text.x = element_text(angle = 35, hjust = 1),
            axis.text.y = element_blank(),
            panel.grid = element_blank()
        )

    wrap_plots(
        p_labels,
        p_logos,
        p1,
        p2,
        p3,
        nrow = 1,
        widths = c(2.4, 1.0, 4, 2, 1.8),
        guides = "collect"
    ) +
        plot_annotation(
            title = paste(
                dataset,
                analysis,
                "motif metrics vs. theoretical"
            )
        )
    }

    final_plot <- heatmap_plot(
        FC_enrichment,
        midpoint = 1,
        log_scale = TRUE,
        plot_title = "Mean Fold Enrichment",
        fill_label = "Fold Change",
        label_fmt = "%.2f"
    )

    plot_filename <- paste0(
        dataset,
        "_",
        analysis,
        "_metrics.png"
    )
    ggsave(
        filename = file.path(analysis_dir, plot_filename),
        plot = final_plot,
        width = 12,
        height = 6,
        dpi = 300
    )
}
