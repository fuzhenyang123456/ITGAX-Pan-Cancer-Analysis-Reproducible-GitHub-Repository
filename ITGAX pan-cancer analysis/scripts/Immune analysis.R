# 免疫浸润-相关性热图
library(magrittr)
library(ggplot2)

dat <- dat[,-1]
dat_name <- split(dat_group$sample, dat_group$group) %>% expand.grid(stringsAsFactors = F)
dat_plot <- lapply(1:nrow(dat_name), function(x){ # x <- 1
  result <- cor.test(dat[,dat_name[x, 1]], dat[,dat_name[x, 2]])
  dat_plot <- data.frame("cor" = result$estimate,
                         "pvalue" = result$p.value)
}) %>% do.call(rbind, .) %>% cbind(dat_name, .)

dat_plot$group1 <- factor(dat_plot$group1, levels = unique(dat_plot$group1))
dat_plot$group2 <- factor(dat_plot$group2, levels = unique(dat_plot$group2))

ggplot(data = dat_plot, aes(x = group2, y = group1, fill = cor)) +
  geom_tile(color = "#FFFFFF", size = 0.5) +
  scale_fill_gradientn(colors = c("#4DBBD5", "#FFFFFF", "#E64B35")) +
  theme_minimal() +
  theme(axis.title = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), 
        axis.ticks.x = element_blank(), axis.line.x = element_blank(),
        axis.ticks.y = element_blank(), axis.line.y = element_blank())

