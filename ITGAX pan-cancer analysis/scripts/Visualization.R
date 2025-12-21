# 箱式图
library(tidyverse)
library(ggplot2)
library(reshape2)

set.seed(100)
data <- data.frame(x = rnorm(100, 2, 1), y = rnorm(100, 1, 1))
data2 <- melt(data)

ggplot(data2, aes(x = variable, y = value, color = variable, fill = variable)) +
  geom_boxplot(alpha = 0.2) +
  theme_bw()

# Lasso系数筛选
library(survival)
library(glmnet)

set.seed(2021)
cvfit = cv.glmnet(x = as.matrix(dat[,c(-1, -2)]), 
                  y = Surv(time = dat$time, event = dat$event), family = "cox",
                  alpha = 1)

coef.min = coef(cvfit, s = "lambda.min") 

plot(cvfit)

# lasso变量轨迹
library(survival)
library(glmnet)

set.seed(2021)
cvfit = cv.glmnet(x = as.matrix(dat[,c(-1, -2)]), 
                  y = Surv(time = dat$time, event = dat$event), family = "cox",
                  alpha = 1)
coef.min = coef(cvfit, s = "lambda.min") 

plot(cvfit$glmnet.fit, xvar = "norm")
plot(cvfit$glmnet.fit, xvar = "lambda")

# 折线图
library(tidyverse)
library(ggplot2)
library(reshape2)
library(car)
library(rstatix)

data
data$id <- 1:nrow(data)
data2 <- gather(data, key = "x", value = "value", -trt, -id)

data3 <- data2 %>% 
  group_by(trt, x) %>% 
  get_summary_stats(value)

for(i in unique(data[,1])){
  data1 <- data[data[,1] == i,]
  print(lapply(data1[,-1], function(x) shapiro.test(x)))
}

for(i in unique(data2$x)){
  data1 <- data2[data2$x == i,]
  print(leveneTest(value~trt, data = data1))
}
anova_test(data = data2, dv = value, wid = id, within = x, between = trt) 

ggplot(data = data3, aes(x = x, y = mean, color = trt, group = trt)) +
  geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), color = "black", width = 0.2) +
  geom_line() +
  geom_point() +
  theme_bw()

