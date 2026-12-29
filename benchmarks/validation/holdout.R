# Compare independently fitted samples and project without using validation gates.
library(timecoursePatterns)
library(ggplot2)
source("benchmarks/lib/integrity.R")
source("workflow/scripts/lib/theme.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
train <- validate_run(args[1])
valid <- validate_run(args[2])
test <- valid$test
fit <- train$fit
stopifnot(!length(intersect(train$test$design$samples$sample, test$design$samples$sample)),
          identical(train$test$design$times, test$design$times),
          identical(fit$settings, valid$fit$settings),
          setequal(c(rownames(train$test$values), train$test$filtered_ids),
                   c(rownames(test$values), test$filtered_ids)))
a <- fit$assignments
b <- valid$fit$assignments
stopifnot(!anyDuplicated(a$feature_id), !anyDuplicated(b$feature_id),
          !anyNA(a$cluster), !anyNA(b$cluster))
idx <- match(a$feature_id, b$feature_id)
both <- !is.na(idx)
message("Selected in both ", sum(both), " of ", length(union(a$feature_id, b$feature_id)),
        " in either. Independent ARI ", mclust::adjustedRandIndex(a$cluster[both], b$cluster[idx[both]]))
print_table <- function(x) message(paste(capture.output(print(x)), collapse = "\n"))
print_table(table(discovery = a$cluster[both], validation = b$cluster[idx[both]]))

pred <- predict(fit, newdata = test$values, samples = test$design$samples)
j <- match(a$feature_id, pred$feature_id)
projected <- pred$cluster[j]
same <- a$cluster == projected
message("Same frozen cluster ", sum(same, na.rm = TRUE), " of ", sum(!is.na(same)),
        " projectable. Missing from validation test ", sum(is.na(j)))
print_table(table(discovery = a$cluster, projected = projected, useNA = "ifany"))
# Use the same original memberships in both curves, including genes that moved.
means <- do.call(cbind, lapply(test$design$cells, function(i) rowMeans(test$values[, i, drop = FALSE])))
means <- means[, test$design$grid[[1]], drop = FALSE]
profiles <- t(scale(t(means)))
stopifnot(identical(rownames(profiles), pred$feature_id))
summaries <- lapply(fit$clusters$cluster, function(k) {
  ix <- which(a$cluster == k)
  use <- ix[!is.na(same[ix])]
  data.frame(cluster = k, label = fit$clusters$label[k], discovery = length(ix),
             selected_both = sum(both[ix]), projectable = length(use),
             retained = sum(same[use]), proportion = mean(same[use]))
})
summary <- do.call(rbind, summaries)
write.table(summary, stdout(), quote = FALSE, row.names = FALSE, sep = "\t")
curves <- do.call(rbind, lapply(summary$cluster, function(k) {
  use <- which(a$cluster == k & !is.na(same))
  label <- sprintf("%d   %s\n%.1f%% retained", k, summary$label[k], 100 * summary$proportion[k])
  data.frame(panel = label, stage = fit$times, split = rep(c("Discovery", "Held out"), each = length(fit$times)),
             z = c(colMeans(fit$profiles[use, , drop = FALSE]),
                   colMeans(profiles[j[use], , drop = FALSE])))
}))
g <- ggplot(curves, aes(stage, z, color = split, linetype = split)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~panel, nrow = 1) +
  scale_color_manual(values = c(Discovery = cat_palette[2], "Held out" = cat_palette[1])) +
  scale_x_continuous(breaks = c(1, 6, 12, 18)) +
  labs(title = "Zebrafish expression profiles across independent embryo pools",
       x = "Developmental stage in sampling order", y = "Mean z-score", color = NULL, linetype = NULL,
       caption = "Lines use the same genes in each panel. Retention measures individual genes reassigned to their original centroid.") +
  theme_publication(base_size = 9, bg = "paper") +
  theme(legend.position = "top", strip.text = element_text(size = 8, face = "bold"),
        plot.title = element_text(size = 12, face = "bold", hjust = 0),
        plot.caption = element_text(size = 8, hjust = 0), plot.margin = margin(10, 12, 10, 10))
save_figure(g, args[3], width = FIG_W_2COL, height = FIG_W_1COL, formats = "png", dpi = 180, bg = col_bg)
