# ---------------------------------------------------------------
# Has antibiotic resistance in Escherichia coli increased over time?
#
# Data : example_isolates, from the AMR package for R
#        (2,000 bacterial isolates from a teaching hospital, 2002-2017)
# Tools: R, AMR package, ggplot2
# ---------------------------------------------------------------

library(AMR)
library(ggplot2)

data(example_isolates)

# STEP 1 -- Keep one isolate per patient per episode.
# A patient sampled repeatedly during one infection would otherwise be
# counted many times, making one resistant patient look like an outbreak.
# The AMR package implements the standard "first isolate" rule.
isolates <- example_isolates[first_isolate(example_isolates), ]

# STEP 2 -- Keep Escherichia coli, the commonest organism in this dataset.
ecoli <- isolates[mo_name(isolates$mo) == "Escherichia coli", ]
cat("E. coli isolates after first-isolate filtering:", nrow(ecoli), "\n")

# STEP 3 -- Group into four-year periods.
# About 17 isolates fall in each single year, too few for a stable
# percentage, so the years are grouped into four periods of four years.
ecoli$year   <- as.integer(format(ecoli$date, "%Y"))
ecoli$period <- cut(ecoli$year,
                    breaks = c(2001, 2005, 2009, 2013, 2017),
                    labels = c("2002-2005", "2006-2009", "2010-2013", "2014-2017"))

# STEP 4 -- Resistance per period for four clinically important antibiotics.
drugs <- c(AMX = "Amoxicillin", CIP = "Ciprofloxacin",
           GEN = "Gentamicin",  SXT = "Co-trimoxazole")

rows <- list()
for (code in names(drugs)) {
  for (p in levels(ecoli$period)) {
    sub <- ecoli[ecoli$period == p & !is.na(ecoli$period), ]
    n   <- sum(!is.na(sub[[code]]))
    if (n >= 30) {
      rows[[length(rows) + 1]] <- data.frame(
        period = p, drug = drugs[[code]],
        resistance = as.numeric(resistance(sub[[code]])) * 100,
        tested = n)
    }
  }
}
trend <- do.call(rbind, rows)

cat("\nResistance by period (%):\n")
print(trend, row.names = FALSE)

# STEP 5 -- Did resistance change between the first and the last period?
# chi-squared test on the counts of resistant vs susceptible isolates.
cat("\nFirst period vs last period (chi-squared test):\n")
for (code in names(drugs)) {
  a <- ecoli[[code]][ecoli$period == "2002-2005" & !is.na(ecoli$period)]
  b <- ecoli[[code]][ecoli$period == "2014-2017" & !is.na(ecoli$period)]
  ta <- c(sum(a == "R", na.rm = TRUE), sum(a %in% c("S", "I"), na.rm = TRUE))
  tb <- c(sum(b == "R", na.rm = TRUE), sum(b %in% c("S", "I"), na.rm = TRUE))
  if (min(sum(ta), sum(tb)) >= 30) {
    tst <- suppressWarnings(chisq.test(rbind(ta, tb)))
    cat(sprintf("  %-16s %4.1f%% -> %4.1f%%   p = %.4f%s\n",
                drugs[[code]], 100 * ta[1] / sum(ta), 100 * tb[1] / sum(tb),
                tst$p.value, ifelse(tst$p.value < 0.05, "  *", "")))
  } else {
    cat(sprintf("  %-16s not enough isolates tested in both periods\n", drugs[[code]]))
  }
}

# STEP 6 -- Plot.
p <- ggplot(trend, aes(period, resistance, group = drug, colour = drug)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.2) +
  labs(title = "Resistance in Escherichia coli, 2002-2017",
       subtitle = "One isolate per patient per episode; periods with >= 30 tested isolates",
       x = NULL, y = "Resistant (%)", colour = NULL,
       caption = "Data: example_isolates, AMR package for R") +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")

ggsave("ecoli_resistance_trend.png", p, width = 7.5, height = 4.5, dpi = 150)
cat("\nSaved plot: ecoli_resistance_trend.png\n")
