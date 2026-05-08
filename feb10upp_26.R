# setwd("C:/Users/jenna/OneDrive/Desktop/R_Working_Directory/R_Project_Fall2025")

HIV <- readRDS("C:/Users/jenna/OneDrive/Desktop/R_Working_Directory/R_Project_Fall2025/rna_project.rds")
dim(HIV)
class(HIV)
HIV

#---

# This creates a new column where each entry is the vector of row counts
HIV$fb_lengths <- lapply(HIV$final_blocks, function(row_blocks) {
  if (length(row_blocks) == 0) return(numeric(0)) # Handle rows with no blocks
  sapply(row_blocks, nrow)
})

HIV$fb_lengths


#---

# 1. Get the max length for every row
max_per_row <- sapply(HIV$fb_lengths, function(x) if(length(x) > 0) max(x) else 0)

# 2. Find the absolute longest block in the whole dataset
absolute_max <- max(max_per_row)

# 3. Find the row index of the sequence that has it
row_index <- which.max(max_per_row)

# 4. Display the result
cat("The longest block is", absolute_max, "rows long, found in row", row_index)

#-----

ws<-HIV[1,]
# ws$link
ws$final_blocks
ws$pairs
ws$link
ws$fb_lengths

#----

# Create a more detailed plot
plot(HIV$sl, HIV$ene, 
     pch = 16, col = rgb(0, 0.4, 0, 0.2), # Green with transparency to see density
     xlab = "Sequence Length (nt)", 
     ylab = "Free Energy (kcal/mol)",
     main = "HIV RNA Stability vs Length")

ggplot(data = HIV, aes(x = sl, y = ene)) + 
  geom_point(color = "darkturquoise", alpha = 0.3) + 
  geom_smooth(method = "lm", color = "red") +
  labs(title = "HIV RNA Stability vs. Length", 
       x = "Sequence Length",
       y = "Minimum Free Energy (kcal/mol)")

# Add a trend line
abline(lm(ene ~ sl, data = HIV), col = "red", lwd = 2)

# saveRDS(HIV,"~/Desktop/RPoject/rna_project.rds")

# Pair length vs. Energy
library(ggplot2)
plot(HIV$pl, HIV$ene, 
     pch = 16, col = rgb(0, 0.4, 0.4, 0.2), # Teal with transparency to see density
     xlab = "Pair Length Length (nt)", 
     ylab = "Free Energy (kcal/mol)",
     main = "HIV Pair Length vs. Energy")

abline(lm(ene ~ pl, data = HIV), col = "maroon", lwd = 2)

# to check, pair length vs sequence length (to make sure its consistent)
plot(HIV$sl, HIV$pl,
     xlab = "Sequence Length",
     ylab = "Pair Length",
     main = "HIV Sequence Length vs. Pair Length")

# average length of a sequence
hist(HIV$sl,
     xlab = "Squence Length",
     ylab = "Frequency",
     main = "HIV Sequence Length")

avg_me <- mean(HIV$sl)
avg_me
avg_med <- median(HIV$sl)
avg_med

# data > 250
library(dplyr)
HIV_new <- HIV %>%
  filter(sl > 299)

HIV_new
dim(HIV_new)
hist(HIV_new$sl,
     xlab = "Squence Length",
     ylab = "Frequency",
     main = "HIV Sequence Length")

# counts of au vs gc pairs
count_au <- str_count(HIV$seq, "AT")
count_gc <- str_count(HIV$seq, "GC")
count_au
count_gc
avg_au <- mean(count_au)

HIV$gc <- str_count(HIV$seq, "AT")
HIV$au <- str_count(HIV$seq, "GC")

hist(HIV$au,
     col = "lightblue",
     xlab = "Number of AU Pairs Per Sequence",
     main = "A-U Pair/Sequence Frequency")

hist(HIV$gc,
     col = "coral1",
     xlab = "Number of GC Pairs Per Sequence",
     main = "GC Pair/Sequence Frequency")

count_purines <- str_count(HIV$seq, "[AG]")
count_pyrim <- str_count(HIV$seq, "[TC]")
count_purines
count_pyrim

HIV$pur <- str_count(HIV$seq, "[AG]")
HIV$pyr <- str_count(HIV$seq, "[TC]")

HIV

hist(HIV$pur,
     col = "lightpink",
     xlab = "Number of Purines Per Sequence",
     main = "Purines per Sequence Frequency")

hist(HIV$pyr,
     col = "coral1",
     xlab = "Number of Pyrimidines Per Sequence",
     main = "Pyrimidines per Sequence Frequency")

plot(HIV$pur, HIV$ene,
     pch = 16, col = rgb(0.3, 0, 0.2, 0.5),
     xlab = "Count of Purines Per Sequence",
     ylab = "MFE of Sequence",
     main = "Number of Purines vs. MFE of Seq")

plot(HIV$pyr, HIV$ene,
     pch = 16, col = rgb(0, 0.2, 0.2, 0.5),
     xlab = "Count of Pyrimidines Per Sequence",
     ylab = "MFE of Sequence",
     main = "Number of Pyrimidines vs. MFE of Seq")

## finding ggag motif
ggag_row <- which(grepl("GGAG", HIV$seq))
print(ggag_row)
count_indices <- sum(which(grepl("GGAG", HIV$seq)))
print(count_indices)

ggag_hiv <- grepl("GGAG", HIV$seq)
no_ggag <- grep("GGAG", HIV$seq, invert = TRUE)
count_y <- sum(str_detect(HIV$seq, "GGAG"))
print(count_y)

library(stringr)
count_noggag <- sum(which(grep("GGAG", HIV$seq, invert = TRUE)))
print(ggag_hiv) # there are definitely a lot with this!
print(no_ggag)
HIV[820, ]
HIV[3219, ]
HIV[3231, ]
HIV[3354, ]
HIV[3359, ]
HIV[3478, ]
HIV[3549, ]
HIV[3819, ]
HIV[4234, ]
HIV[4420, ]
HIV[4423, ]
HIV[4425, ]
HIV[4524, ]
HIV[4569, ]
HIV[5325, ]
HIV[5327, ]
HIV[5352, ]

## grep checks nucleotide positions
ggag_pos <- gregexpr("GGAG", HIV$seq)
print(ggag_pos)

## number of motifs vs free energy
library(stringr)
HIV$ggag_count <- str_count(HIV$seq, pattern = "GGAG")
print(HIV)
HIV

## ggag frequency vs ene
plot(HIV$ggag_count, HIV$ene, 
     pch = 16, col = rgb(0.2, 0, 0.2, 0.2), # Purple with transparency to see density
     xlab = "GGAG Motif Frequency", 
     ylab = "Free Energy (kcal/mol)",
     main = "HIV RNA Stability vs GGAG Motif Frequency")

## sl vs ggag frequency
plot(HIV$sl, HIV$ggag_count, 
     pch = 16, col = rgb(0.5, 0, .1, 0.2), # Pink with transparency to see density
     xlab = "Sequence Length", 
     ylab = "GGAG Motif Frequency",
     main = "HIV Sequence Length vs GGAG Motif Frequency")
