## calculate MRS models in LURIC

setwd("/path/to/MRS/")

library(data.table)
library(DescTools)

data <- fread("MRS_pheno_bacon.txt")

#load celltypes
library(readr)
cc <- read_csv("path/to/cell_type_composition.csv")
cc$ID <- paste0("X", cc$rn)

data <- merge(data, cc, by="ID")

#calculate age
data$age <- difftime(data$labdate, data$birthday, units="days")
data$age <- as.numeric(substr(data$age,1,5))/365.25

#change MRS label
names(data)[names(data) =="P5e-07"] <- "MRS_AUD"

#standardize alc
data$total_alc_scale <- scale(data$total_alc)
data$age <- scale(data$age)
data$CD4T_IDOLOpt <- scale(data$CD4T_IDOLOpt)
data$CD8T_IDOLOpt <- scale(data$CD8T_IDOLOpt)
data$BCell_IDOLOpt <- scale(data$BCell_IDOLOpt)
data$Mono_IDOLOpt <- scale(data$Mono_IDOLOpt)
data$NK_IDOLOpt <- scale(data$NK_IDOLOpt)

# calculate linear model
mod <- lm(total_alc_scale ~ MRS_AUD + sex + age + CD8T_IDOLOpt + CD4T_IDOLOpt + NK_IDOLOpt + BCell_IDOLOpt + Mono_IDOLOpt, data=data)                       
summary(mod)

#explained variance
ve <- anova(mod)
modss <- ve$`Sum Sq`

print(cbind(ve, PctExp=modss/sum(modss)*100))

#descriptives alc
mean(data$total_alc) #16.61158
sd(data$total_alc) #24.46656
median(data$total_alc) #3.08

#descriptives age
mean(data$age) #62.85
sd(data$age) #10.6

table(data$sex)

#alcohol per week
data$alc_week <- 7*data$total_alc

#is heavy drinker? 14g alcohol per drink --> at least 5 drinks per day --> 70g per day male, 56 g per female
data$heavy_alc <- 0
data$heavy_alc[(data$total_alc>69 & data$sex==1) | data$alc_week > 210] <- 1
data$heavy_alc[(data$total_alc>55 & data$sex==2) | data$alc_week > 112] <- 1
data$heavy_alc <- as.factor(data$heavy_alc)

table(data$heavy_alc)
#no  yes 
#1595  939 

#plot alcohol consumption in LURIC
library(ggplot2)
alc <- ggplot(data, aes(x=total_alc,fill = heavy_alc)) +
  geom_density(alpha=0.7) + xlim(0,120) +
  theme_classic() + xlab("alcohol consumption (grams/day)") + 
  scale_fill_manual(values = c("#004B96", "#BE0028"))

alc2 <- ggplot(data, aes(x=total_alc)) + ylim(0,0.06) +
  geom_density(fill="#004B96",alpha=0.7) + xlim(0,120) +
  theme_classic() + xlab("alcohol consumption (grams/day)")

ggsave("LURIC_alcohol_consumption_by_group.png", alc, dpi=400, width=6, height=4)

ggsave("LURIC_alcohol_consumption.png", alc2, dpi=400, width=6, height=4)


#logistic model for heavy alcohol consumption

table(data$sex, data$heavy_alc)

mod2 <- glm(heavy_alc ~ MRS_AUD + sex + age + CD8T_IDOLOpt + CD4T_IDOLOpt + NK_IDOLOpt + 
              BCell_IDOLOpt + Mono_IDOLOpt, data=data, family = binomial())                       
summary(mod2)
anova(mod2)

library(performance)
r2_nagelkerke(mod2)

mod3 <- glm(heavy_alc ~ sex + age + CD8T_IDOLOpt + CD4T_IDOLOpt + NK_IDOLOpt + 
              BCell_IDOLOpt + Mono_IDOLOpt, data=data, family = binomial())                       
summary(mod3)
anova(mod3)

#compare model performances
anova(mod2, mod3, test = "Chisq")

library(pROC)
prediction <- predict(mod2, data, type="response")
roc_object <- roc(data$heavy_alc, prediction)
prediction<- ifelse(prediction > 0.5,1,0) # Probability check

auc(roc_object)

png("MRS_AUCplot_bacon.png", res =100, width=600, height=480)
plot(roc_object, print.auc = TRUE, main ="ROC curve - Heavy Drinking by MRS")
dev.off()
#

#plots
library(ggplot2)
library(ggpubr)

p1 <- ggplot(data, aes(x=MRS_AUD, y=total_alc)) +
  geom_point(size=1.5) + geom_smooth(method='lm', color='#003E65') + xlab("MRS of AUD") +
  ylab("alcohol consumption per day (g)") + theme_classic()


p2 <- ggplot(data, aes(x=MRS_AUD, y=heavy_alc)) + geom_point() +
  stat_smooth(method="glm", color="#003E65", se=FALSE, 
              method.args = list(family=binomial)) + xlim(0,0.2) + xlab("MRS of AUD") +
  theme_classic() + ylab("heavy drinking") #+ title("MRS prediction of heavy drinking")


ggsave(file="MRS_alcohol_consumption_bacon.png", plot= p1, width=5, height =4, dpi=400)
ggsave(file="MRS_heavy_drinking_bacon.png", plot= p2, width=5, height =4, dpi=400)

