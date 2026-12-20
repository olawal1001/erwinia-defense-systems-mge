library(readr)
library(ggpubr)
library(ggplot2)
library(reshape2)
library(stringi)
library(dplyr)
library(tidyr)
library(stringr)
library(gridExtra)

setwd("C:/Users/Lawal/Desktop/Data/CheckV")

list1= list.dirs(recursive = F)
list1=list.files(path = ".", pattern = "quality_summary.tsv", recursive = T)

checkv_tables=list()
for (i in 1:length(list1)){
  file1= read_table(paste0(list1[i]))
  file1$Genome=paste0(list1[i])
  checkv_tables=rbind(checkv_tables, file1)  
  print(paste0(i))
}
checkv_tables$Genome2 = gsub("_genomic_virus*.*", "",
                             gsub("CheckV.","",checkv_tables$Genome))

checkv_tables2=filter(checkv_tables, completeness>=95)%>%dcast(Genome2~., value.var = "Genome2", length)%>%
  select(Viral_Count=".", Genome2)

setwd("C:/Users/Lawal/Desktop/Data/geNomad")

#GENOMAD 
list4= list.files(path = ".", pattern = "_genomic_virus_summary.tsv", recursive = T)

Genomad_tables=list()
for (i in 1:length(list4)){
  file1= read_table(paste0(list4[i]))
  file1$Genome=paste0(list4[i])
  Genomad_tables=rbind(Genomad_tables, file1)  
  print(paste0(i))
}

df= as.data.frame(Genomad_tables)
Genomad_tables$Genome2 = gsub("_genomic_summary*.*","" , gsub("geNomad.", "",Genomad_tables$Genome))
Genomad_tables=Genomad_tables%>%
  separate(Kingdom,
           into = c("Kingdom","Phylum","Class","Order","Family","Genus","Species"),
           sep = ";", fill = "right", extra = "merge")


prediction_table = full_join(x = Genomad_tables,
                             y = checkv_tables,
                             by=c("Genome2")) 

setwd("C:/Users/Lawal/Desktop/Data/CheckM2")

#CHECKM2
list2=list.files(path = ".", pattern = "quality_report.tsv", recursive = T)
checkm2_tables=list()
for (i in 1:length(list2)){
  file1=read_table(paste0(list2[i]))
  file1$Genome=paste0(list2[i])
  checkm2_tables=rbind(checkm2_tables, file1)
  print(paste0(i))
}
df=as.data.frame(checkm2_tables)


df$Genome= gsub("1_.*.*", "1", gsub("checkm.", "",df$Genome))
checkm2_tables$Genome2=  gsub("*_genomic/quality_report.*","" , gsub("CheckM2.", "",checkm2_tables$Genome))


write.csv(df, file = 'checkmresults.csv')






setwd("C:/Users/Lawal/Desktop/Data/DefenseFinder")



#DEFENSE_FINDER 
list3= list.files(path = ".", pattern = "genomic_defense_finder_systems.tsv", recursive = T)
defense_finder_tables=list()
for (i in 1:length(list3)){
  file1= read_table(paste0(list3[i]))
  file1$Genome=paste0(list3[i])
  defense_finder_tables=rbind(defense_finder_tables, file1)  
  print(paste0(i))
}

df=as.data.frame(defense_finder_tables)
df$Genome= gsub("1_.*.*","1" , gsub("defense_finder.", "",df$Genome))

defense_finder_tables$Genome2= gsub("*_genomic_defense_finder_systems.*","" , gsub("_genomic/.*$", "", gsub("DefenseFinder.", "",defense_finder_tables$Genome)))

write.csv(df, file = 'defense_finder.csv')


defense_finder_table2=dcast(defense_finder_tables, type+Genome2~., value.var = "Genome2", length)%>%
  select(DF_system_Count=".", type, Genome2)

prediction_table$virus_presence=prediction_table$completeness
for (i in 1:nrow(prediction_table)){ 
  if (is.na(prediction_table[i, "completeness"])){
    prediction_table[i, "virus_presence"]=0} 
  else if 
  (prediction_table[i, "completeness"]<100){
    prediction_table[i, "virus_presence"]=0
  }
  else{
    prediction_table[i, "virus_presence"]=1
  } 
}

prediction_table$virus_presence=prediction_table$completeness
prediction_table$virus_presence[is.na(prediction_table$completeness)]=0
prediction_table$virus_presence[(prediction_table$completeness)<100]=0
prediction_table$virus_presence[(prediction_table$completeness)!=0]=1

virus_presence_absence=dcast(prediction_table,
                             Genome2~., value.var ="virus_presence", sum)%>%
  select(phage_pr=".", Genome2)
Quality_table=filter(checkm2_tables, Completeness>=95&Contamination<=5) 


plot_data = full_join(virus_presence_absence, Quality_table , by = "Genome2")%>%
  filter( Completeness>=90&Contamination<=5) %>%filter(!str_detect(Genome2,"MAG"))

checkv_tables2=filter(checkv_tables, completeness>=95)%>%dcast(Genome~., value.var = "Genome", length)%>%
  select(Viral_Count=".", Genome2=Genome)

defense_finder_table2=dcast(defense_finder_tables, type+Genome2~., value.var = "Genome2", length)%>%
  select(DF_system_Count=".", type, Genome2)



merged_table= full_join(checkv_tables2, defense_finder_table2)%>%
  full_join(select( checkm2_tables, Genome2, everything()))%>%
  filter(Completeness>=95&Contamination<=5)



merged_table$Viral_Count[is.na(merged_table$Viral_Count)]=0
merged_table=as.data.frame(merged_table)
merged_table_2=dcast(data=merged_table, Genome2+Viral_Count~type, value.var = "DF_system_Count", sum, fill = 0)%>%
  gather(-c("Genome2", "Viral_Count"), key="type", value="DF_system_Count" )
#merged_table_3=full_join(merged_table_2, mge_tables, by=Genome)


merged_table_2$DF_system_pr=merged_table_2$DF_system_Count
merged_table_2$DF_system_pr[merged_table_2$DF_system_Count>0]="Presence"
merged_table_2$DF_system_pr[merged_table_2$DF_system_Count==0]="Absence"

defense_system_prime=merged_table_2%>%
  filter(type %in% c("Cas","Dnd", "Mok_Hok_Sok", "Prometheus", "Retron","RM"))


all_stats_results = data.frame()
for (sys in systems){ 
  test_data=defense_system_prime%>%
    filter(type==sys)%>%
    filter(!is.na(Viral_Count))
  test1=shapiro.test(resid(lm((test_data$Viral_Count+1)~test_data$DF_system_pr)))
  if (test1$p.value<0.05){
    test2=t.test((test_data$Viral_Count+1)~test_data$DF_system_pr)
  } else {
    test1=shapiro.test(resid(lm(log10(test_data$Viral_Count+1)~test_data$DF_system_pr)))
    if (test1$p.value>0.05){
      test2=t.test(log10(test_data$Viral_Count+1)~test_data$DF_system_pr)
    }  else{
      test2=t.test(base::rank(test_data$Viral_Count)~test_data$DF_system_pr)
    }
  }
  m1=data.frame(
    Group = paste0(sys),
    t=paste0(test1$p.value),
    s=paste0(test2$p.value)
  )
  print(m1)
  all_stats_results=rbind(all_stats_results, m1)
  
 plot=ggplot(defense_system_prime, aes(x=DF_system_pr, y=Viral_Count + 1, fill=DF_system_pr))+geom_boxplot(outlier.shape = NA, width = 0.6) + geom_jitter(position = position_jitter(height = 0.1), alpha = 0.3, size = 0.8) + labs(title = paste("Defense system:", sys),subtitle = paste("p-value:", round(test2$p.value, 6)))
}
print(plot)
all_stats_results$s = as.numeric(all_stats_results$s)
all_stats_results$p_adj = p.adjust(all_stats_results$s, method = "BH")
all_stats_results$Significance = ifelse(all_stats_results$p_adj < 0.05, "Significant", "NS")
print(all_stats_results)
 
test_data2 = defense_system_prime %>%
  filter(!is.na(Viral_Count)) %>%
  filter(type %in% systems)


stats_for_plot <- all_stats_results %>%
  mutate(s = as.numeric(s)) %>%
  mutate(p_stars = case_when(
    s < 0.0001 ~ "****",
    s < 0.001 ~ "***",
    s < 0.01  ~ "**",
    s < 0.05  ~ "*",
    TRUE      ~ "ns"
  ))

label_data=stats_for_plot %>%
  rename(Type=Group) %>%
  filter(Type %in% c("Cas", "Dnd", "Mok_Hok_Sok", "Prometheus", "Retron", "RM"))
ggplot(test_data2, aes(x = Viral_Count, y =DF_system_pr, fill = DF_system_pr)) + 
  geom_boxplot(outlier.shape = NA, width = 0.6) + 
  geom_jitter(position = position_jitter(height = 0.1), alpha = 0.3, size = 0.8) +
  facet_wrap(~Type, ncol = 1, strip.position = "left") + 
  scale_fill_manual(values = c("Presence" = "maroon", "Absence" = "#99D8C9")) +
  geom_text(data = label_data, aes(label = p_stars), x = Inf, y = Inf,  hjust = 1.5, vjust = 1.5, size = 4, fontface = "bold", inherit.aes = FALSE) +
   theme_bw() + theme(strip.background = element_rect(fill = "white"), strip.text.y.right  = element_text(angle = 0, face = "bold", size = 10), strip.placement = "outside", legend.position = "right", axis.title = element_text(face = "bold")
  ) + labs( x = expression((Predicted~ Phage ~ Number ~ per ~ Genome)), y = "Defense System Type", fill = "Status")


#ggplot(defense_system_prime, aes(x=DF_system_Count, y=Viral_Count))+geom_point()+geom_smooth(method = "lm")+facet_wrap(~type)+stat_cor(method = "spearman")
#ggplot(defense_system_prime, aes(x=DF_system_Count, y=Viral_Count))+geom_jitter(position = position_jitterdodge(jitter.width = 0.2))+geom_smooth(method = "lm")+facet_wrap(~type, scales="free")+stat_cor(method = "spearman")
#ggplot(defense_system_prime, aes(x=DF_system_Count, y=Viral_Count))+geom_jitter(position = position_jitterdodge(jitter.width = 0.01))+geom_smooth(method = "lm")+facet_wrap(~type, scales="free")+stat_cor(method = "spearman")
#ggplot(defense_system_prime, aes(x=DF_system_Count, y=Viral_Count))+geom_jitter(position = position_jitterdodge(jitter.width = 0.05))+geom_smooth(method = "lm")+facet_wrap(~type, scales="free")+stat_cor(method = "spearman")
#ggplot(defense_system_prime, aes(x=DF_system_Count, y=Viral_Count))+geom_pointrange(stat="summary")+facet_wrap(~type, scales="free")+stat_cor(method = "spearman") +geom_smooth()

freq_data=defense_system_prime %>%
  filter(type %in% systems) %>%
  group_by(type) %>%
  summarise(Total_Count = sum(DF_system_Count > 0))
ggplot(freq_data, aes(x = type, y = Total_Count, fill = type)) + geom_bar(stat = "identity", color = "black", width = 0.7) + geom_text(aes(label = Total_Count), vjust = -0.5, fontface = "bold") +
  theme_classic() + scale_fill_brewer(palette = "Set3") + labs(x = "Defense System Type", y = "Number of Genomes") + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"), legend.position = "none")



#PHAGE-ANTIPHAGE SYSTEM 
setwd("C:/Users/Lawal/Desktop/Data/checkv_defensefinder")
phage_defense_finder_table=list()
listC= list.files(path = ".", pattern = "viruses_defense_finder_systems.tsv", recursive = T)
phage_defense_finder_tables=list()
for (i in 1:length(listC)){
  file1= read_table(paste0(listC[i]))
  file1$Genome=paste0(listC[i])
  phage_defense_finder_table=rbind(phage_defense_finder_table, file1)  
  print(paste0(i))
}

df=as.data.frame(phage_defense_finder_table)
phage_defense_finder_table$Genome2= gsub("*viruses_defense_finder_systems.*","" , gsub("_genomic_virus/.*$", "", gsub("DefenseFinder.", "",phage_defense_finder_table$Genome)))

phage_defense_system_prime=dcast(phage_defense_finder_table, Genome2~type, value.var = "type", length)%>%gather(-Genome2, value = "Count", key="Type")
systems=c("Cas","Dnd", "Mok_Hok_Sok", "Prometheus", "Retron", "RM")

freq_dataII=phage_defense_system_prime%>%
  filter(Type %in% systems) %>%
  group_by(Type) %>%
  summarise(Total_Count=sum(Count > 0))
ggplot(freq_dataII, aes(x = Type, y = Total_Count, fill = Type)) +geom_bar(stat = "identity", color = "black", width = 0.7) +
  geom_text(aes(label = Total_Count), vjust = -0.5, fontface = "bold") + theme_classic() + scale_fill_brewer(palette = "Set2") + labs(
    x = "Defense System Type",y = "Phages present in genomes") +theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
                                                                      legend.position = "none")

#PLASMID-ANTIPHAGE SYSTEMS
setwd("C:/Users/Lawal/Desktop/Data/plasmid-antiphage-systems")

list13=list.files(path = ".", pattern = "genomic_plasmid_proteins_defense_finder_systems.tsv", recursive = T)
plasmid_defense_finder_tables=list()
for (i in 1:length(list13)){
  file1= read_table(paste0(list13[i]))
  file1$Genome=paste0(list13[i])
  plasmid_defense_finder_tables=rbind(plasmid_defense_finder_tables, file1)  
  print(paste0(i))
}
df=as.data.frame(plasmid_defense_finder_tables)
plasmid_defense_finder_tables$Genome= gsub("_genomic.*$", "",plasmid_defense_finder_tables$Genome)
plasmid_defense_finder_tables$Genome2= gsub("_genomic.*$", "",plasmid_defense_finder_tables$Genome)

plasmid_defense_systems_prime=dcast(plasmid_defense_finder_tables, Genome~type, value.var = "type", length)%>%gather(-Genome, value = "Count", key="Type")

systems=c("Cas","Dnd", "Mok_Hok_Sok", "Prometheus", "Retron", "RM")

freq_dataIII=plasmid_defense_systems_prime%>%
  filter(Type %in% systems) %>%
  group_by(Type) %>%
  summarise(Total_Count=sum(Count > 0))

ggplot(freq_dataIII, aes(x = Type, y = Total_Count, fill = Type)) + geom_bar(stat = "identity", color = "black", width = 0.7) + geom_text(aes(label = Total_Count), vjust = -0.5, fontface = "bold") + theme_classic() +
  scale_fill_brewer(palette = "Set3") + labs(x = "Defense System Type", y = "Plasmid Proteins") +theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),legend.position = "none")

#MOBILE-GENETIC-ELEMENTS
setwd("C:/Users/Lawal/Desktop/Data/mobile_genetic_elements")
listP=list.files(path = ".", pattern = "genomic_prots.faa.tsv", recursive = F)
col_names=c("qseqid","sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore")
mge_tables=list()
for (i in 1:length(listP)){
  file1= read_tsv(listP[i],  col_names = col_names)
  file1$Genome=paste0(listP[i])
  mge_tables=rbind(mge_tables, file1)  
  print(paste0(i))
}
df=as.data.frame(mge_tables)
mge_tables=mge_tables%>%
  separate(`sseqid`,
           into = c("mobileOG ID","Gene","Accession Number","Category","Initiation","Copy"),
           sep = "\\|", fill = "right", extra = "merge")
df_mge=mge_tables%>%
  mutate(Class=case_when(
    grepl("tnp|transpos|nt|insertion sequence|IS", Gene,ignore.case = TRUE)~ "Transposons",
    grepl("Plasmid", Copy, ignore.case = TRUE )~ "Plasmids",
    grepl("integrase|intI|recombinase|xer|excision", Category, ignore.case = TRUE )~ "Integrases", 
    TRUE~"Other Group"
  ))
systems=c("Cas","Dnd", "Mok_Hok_Sok", "Prometheus", "Retron", "RM")
classes=c("Plasmids", "Transposons", "Integrases")

df_mge_unique <- df_mge %>% distinct(Genome2=Genome, .keep_all = TRUE)
system_subset_unique <- system_subset %>% distinct(Genome2, .keep_all = TRUE)

mge_phage=full_join(x =df_mge_unique,
                     y =system_subset_unique, 
                     by=c("Genome2"))
df_counts= defense_finder_tables %>%
  group_by(Genome2) %>%
  summarise(
    Cas = sum(type == "Cas", na.rm = TRUE),
    RM  = sum(type == "RM", na.rm = TRUE),
    Retron = sum(type == "Retron", na.rm = TRUE),
    Dnd = sum(type == "Dnd", na.rm = TRUE),
    Mok_Hok_Sok = sum(type == "Mok_Hok_Sok", na.rm = TRUE),
    Prometheus = sum(type == "Prometheus", na.rm = TRUE)
  )

mge_counts=df_mge %>%
  group_by(Genome2=Genome) %>%
  summarise(
    Plasmids = sum(Class == "Plasmids", na.rm = TRUE),
    Transposons = sum(Class == "Transposons", na.rm = TRUE),
    Integrases = sum(Class == "Integrases", na.rm = TRUE)
  )
mge_counts=full_join(df_counts, mge_counts, by = "Genome2")
#I ran into a problem with the statistics 

#MGE_DEFENSE_SYSTEM

library(dplyr)

# 1. Clean and Classify MGE Table
df_mge <- mge_tables %>%
  mutate(Class = case_when(
    grepl("tnp|transpos|nt|insertion sequence|IS", Gene, ignore.case = TRUE) ~ "Transposons",
    grepl("Plasmid", Copy, ignore.case = TRUE) ~ "Plasmids",
    grepl("integrase|intI|recombinase|xer|excision", Category, ignore.case = TRUE) ~ "Integrases", 
    TRUE ~ "Other Group"
  ))

systems <- c("Cas", "Dnd", "Mok_Hok_Sok", "Prometheus", "Retron", "RM")
classes <- c("Plasmids", "Transposons", "Integrases")

# FIX: Changed '==' to '%in%' to filter vectors correctly
mge_defense <- mge_phage %>%
  select(Genome2, Type, Class) %>%
  filter(Type %in% systems) %>%
  filter(!is.na(Class)) %>%
  filter(!is.na(Type))

# 2. Build Count Matrix Summaries
df_counts <- defense_finder_tables %>%
  group_by(Genome2) %>%
  summarise(
    Cas = sum(type == "Cas", na.rm = TRUE),
    RM  = sum(type == "RM", na.rm = TRUE),
    Retron = sum(type == "Retron", na.rm = TRUE),
    Dnd = sum(type == "Dnd", na.rm = TRUE),
    Mok_Hok_Sok = sum(type == "Mok_Hok_Sok", na.rm = TRUE),
    Prometheus = sum(type == "Prometheus", na.rm = TRUE)
  )

mge_counts <- df_mge %>%
  group_by(Genome2 = Genome) %>%
  summarise(
    Plasmids = sum(Class == "Plasmids", na.rm = TRUE),
    Transposons = sum(Class == "Transposons", na.rm = TRUE),
    Integrases = sum(Class == "Integrases", na.rm = TRUE)
  )

mge_counts <- full_join(df_counts, mge_counts, by = "Genome2")

# 3. Execution of Statistical Testing Loop
stats_list <- list()

for (mge in classes) {
  for (sys in systems) {
    
    # 1. Clean data for this specific pair (removing NAs up front!)
    clean_pair_data <- mge_counts %>%
      select(all_of(c(mge, sys))) %>%
      filter(!is.na(.data[[mge]]), !is.na(.data[[sys]]))
    
    x = clean_pair_data[[mge]]
    y = clean_pair_data[[sys]]
    
    # Safety Check: If the columns are empty after dropping NAs, skip
    if (length(x) < 3 || length(y) < 3) next
    
    # 2. Grouping Logic
    if (sum(x == 0) > 5) {
      group = ifelse(x > 0, "Present", "Absent")
    } else {
      med_val = median(x, na.rm = TRUE)
      group = ifelse(x > med_val, "High_Abundance", "Low_Abundance")
    }
    
    group_f = as.factor(group)
    
    # --- THE ULTIMATE DIAGNOSTIC PRINT ---
    print(paste("Testing MGE:", mge, "with System:", sys))
    print("Table of your groups:")
    print(table(group_f))
    print(paste("Unique values in Defense System (y):", length(unique(y))))
    
    # --- LAUNCHPAD SAFETY GUARD ---
    # This prevents the crash. If groups or defense data are flat lines, skip!
    if (length(levels(group_f)) < 2 || length(unique(y)) < 2) {
      message("Skipping this pair because there is no variation in the data!\n")
      next
    }
    
    # 3. Statistical Pipeline
    testI = shapiro.test(resid(lm(y ~ group_f))) 
    
    if (testI$p.value < 0.05) {
      testII = wilcox.test(y ~ group_f)
    } else {
      test_log = shapiro.test(resid(lm(log10(y + 1) ~ group_f)))
      if (test_log$p.value > 0.05) {
        testII = t.test(log10(y + 1) ~ group_f)
      } else {
        testII = t.test(y ~ group_f)
      }
    }
    
    stats_list[[paste(mge, sys, sep="_")]] <- data.frame(
      MGE_Class = mge,
      Defense_System = sys,
      P_Value = testII$p.value
    )
    
  } 
}

# Combine final results
if (length(stats_list) > 0) {
  final_stats_df <- do.call(rbind, stats_list)
  print(final_stats_df)
}

data_mge%>% 
  select(MGE, Defense_Systems, R, p_val, p_adj, stars) %>%
  arrange(p_val)

mge_boxplot=mge_counts%>% 
  pivot_longer(cols = c(Cas, RM, Retron, Dnd, Mok_Hok_Sok, Prometheus), 
               names_to = "Defense_System",
               values_to = "Defense_Count")%>% 
  filter(!is.na(Defense_Count))%>%
  mutate(Status = ifelse(Defense_Count > 0, "Present", "Absent")) %>%
  mutate(Status = factor(Status, levels = c("Absent", "Present")))
#1. Integrases 
ggplot(mge_boxplot, aes(x = Status, y = log10(Integrases+1), fill = Status)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.6) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 1, color = "grey30") +
  
  facet_wrap(~Defense_System, scales = "free_y") +
  scale_fill_manual(values = c("Absent" = "#FFFFCC", "Present" = "#99D8C9")) +
  
  stat_compare_means(label = "p.signif", method = "wilcox.test", label.x = 1.5) +
  labs(
    x = "Defense System Status",
    y = "log10(Integrases)") +
  theme_minimal() +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank()
  )

#2. Plasmids
ggplot(mge_boxplot, aes(x = Status, y = log10(Plasmids+1), fill = Status)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.6) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 1, color = "grey30") +
  
  facet_wrap(~Defense_System, scales = "free_y") +
  scale_fill_manual(values = c("Absent" = "#FFFFCC", "Present" = "#99D8C9")) +
  
  stat_compare_means(label = "p.signif", method = "wilcox.test", label.x = 1.5) +
  labs(
    x = "Defense System Status",
    y = "log10(Plasmids)") +
  theme_minimal() +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank()
  )

#3. Transposons
ggplot(mge_boxplot, aes(x = Status, y = log10(Transposons+1), fill = Status)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.6) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 1, color = "grey30") +
  
  facet_wrap(~Defense_System, scales = "free_y") +
  scale_fill_manual(values = c("Absent" = "#FFFFCC", "Present" = "#99D8C9")) +
  
  stat_compare_means(label = "p.signif", method = "wilcox.test", label.x = 1.5) +
  labs(
    x = "Defense System Status",
    y = "log10(Transposons)") +
  theme_minimal() +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank()
  )


#MGE_CORRELATION

mge_phage=full_join(x =df_mge_unique,
                    y =system_subset_unique, 
                    by=c("Genome2"))


classes=c("Plasmids", "Transposons", "Integrases")
stats= data.frame()
target_classes <- c("Plasmids", "Transposons", "Integrases")

# 2. Process everything in one efficient block
stats_results <- mge_phage %>%
  # Filter to your specific classes and remove NAs 
  filter(Class %in% target_classes) %>%
  filter(!is.na(phage_pr), !is.na(presence)) %>%
  # Group by Class to perform the test on each subset automatically
  group_by(Class) %>%
  # Ensure each group has both levels of 'presence' and enough rows
  filter(n_distinct(presence) == 2, n() >= 3) %>%
  # Calculate the results
  summarise(
    n_samples = n(),
    # Using Wilcoxon as it handles the N > 5000 limit and non-normal data
    p_val = wilcox.test(phage_pr ~ presence)$p.value,
    median_phage = median(phage_pr),
    mean_phage = mean(phage_pr)
  )

# 3. View your final table
print(stats_results)

for (i in target_classes) {
  
  # 1. Filter and clean
  test_data <- mge_phage %>%
    filter(Class == i) %>%
    filter(!is.na(phage_pr), !is.na(presence)) %>%
    mutate(presence_num = as.numeric(as.factor(presence)))
  
  if (nrow(test_data) < 3) next
  
  # 2. Downsample for plotting (50k is perfect for a 6M row dataset)
  plot_sub <- test_data %>% sample_n(min(nrow(test_data), 50000))
  
  boot_mean <- function(data, indices) {
    # We use drop = TRUE to ensure we get a simple numeric vector
    return(mean(data[indices, "phage_score", drop = TRUE]))
  }
  
  # 2. Initialize results list
  boot_results_list <- list()
  
  # 3. Loop using your EXACT labels: "Presence" and "Absence"
  target_classes <- c("Integrases", "Plasmids", "Transposons")
  target_presence <- c("Presence", "Absence")
  
  for (cl in target_classes) {
    for (pres in target_presence) {
      
      # Filtering with exact string matching
      sub_data <- mge_genome_summary %>% 
        filter(Class == cl, presence == pres)
      
      # Diagnostic message to track progress
      message(paste("Processing:", cl, "-", pres, "| Genomes found:", nrow(sub_data)))
      
      if(nrow(sub_data) >= 5) {
        # Run the bootstrap
        b <- boot(data = sub_data, statistic = boot_mean, R = 1000)
        
        # Calculate Percentile Confidence Interval
        boot_ci <- boot.ci(b, type = "perc")
        
        # Store in a clean data frame
        boot_results_list[[paste(cl, pres)]] <- data.frame(
          Class = cl, 
          Presence = pres, 
          Mean = b$t0, 
          Lower_CI = boot_ci$percent[4], 
          Upper_CI = boot_ci$percent[5]
        )
      }
    }
  }
  
  # 4. Combine and Plot
  boot_results_final <- bind_rows(boot_results_list)
  
  if (nrow(boot_results_final) > 0) {
    ggplot(boot_results_final, aes(x = Presence, y = Mean, fill = Presence)) +
      geom_bar(stat = "identity", alpha = 0.8, width = 0.7) +
      geom_errorbar(aes(ymin = Lower_CI, ymax = Upper_CI), width = 0.2, size = 0.8) +
      facet_wrap(~Class) +
      theme_minimal() +
      scale_fill_manual(values = c("Absence" = "#FFFFCC", "Presence" = "#99D8C9")) +
      labs(
        title = "Mean Phage Scores by MGE Class",
        subtitle = "Bootstrap 95% Confidence Intervals (Genome-Level)",
        y = "Mean Phage Abundance",
        x = ""
      )
  } else {
    print("Check your console messages; something is still preventing matches.")
  }
  
#PATHOGENICITY PHENOTYPES 
  setwd("C:/Users/Lawal/Desktop/Data/phi-plasmidII")
  list12=list.files(path = ".", pattern = "plasmid_proteins.faa.tsv", recursive = F)
  col_names=c("qseqid","sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore")
  phi_plasmid_tables=list()
  for (i in 1:length(list12)){
    file1= read_tsv(list12[i],  col_names = col_names)
    file1$Genome=paste0(list12[i])
    phi_plasmid_tables=rbind(phi_plasmid_tables, file1)  
    print(paste0(i))
  }
  
  df=as.data.frame(phi_plasmid_tables)
  phi_plasmid_tables$Genome = gsub("_genomic_plasmid_proteins.faa.tsv","",phi_plasmid_tables$Genome)
  phi_plasmid_tables=phi_plasmid_tables%>%
    separate(`sseqid`,
             into = c("UniprotID","Accession","Gene","Hostcode","Specie","Phenotype"),
             sep = "#", fill = "right", extra = "merge")
  

  setwd("C:/Users/Lawal/Desktop/Data/mge-plasmidII")
  list11=list.files(path = ".", pattern = "plasmid_proteins.faa.tsv", recursive = F)
  col_names=c("qseqid","sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore")
  plasmid_tables=list()
  for (i in 1:length(list11)){
    file1= read_tsv(list11[i],  col_names = col_names)
    file1$Genome=paste0(list11[i])
    plasmid_tables=rbind(plasmid_tables, file1)  
    print(paste0(i))
  }
  
  df=as.data.frame(plasmid_tables)
  plasmid_tables$Genome = gsub("plasmid_proteins.faa.tsv","",plasmid_tables$Genome)
  plasmid_tables$Genome = gsub("_genomic_","",plasmid_tables$Genome)
  
  plasmid_tables=plasmid_tables%>%
    separate(`sseqid`,
             into = c("mobileOG ID","Gene","Accession Number","Category","Initiation","Copy"),
             sep = "\\|", fill = "right", extra = "merge")
  
  combined_plasmid_table=plasmid_tables%>% 
    full_join(phi_plasmid_tables, by = c("Genome"))
  
  
  filtered_plasmids=combined_plasmid_table%>%
    filter(
      str_detect(Phenotype, "reduced_virulence") | 
        str_detect(Phenotype, "loss_of_pathogenicity") | 
        str_detect(Phenotype, "plant_avirulence_determinant") 
    )
  
  filtered_plasmids=filtered_plasmids%>%
    mutate(Summary = case_when(
      str_detect(Phenotype, "loss_of_pathogenicity") ~ "Essential Pathogenicity",
      str_detect(Phenotype, "reduced_virulence") ~ "Virulence Enhancer",
      str_detect(Phenotype, "plant_avirulence_determinant") ~ "Immune System Effector",
      TRUE ~ "Other"
    ))
  
  
  summary_counts=filtered_plasmids %>%
    group_by(Summary)%>%
    summarise(Count = n())
  
  #chi_test=chisq.test(summary_counts$Count)
  #p_val_text=paste("p-value:", format.pval(chi_test$p.value))
  
  
  v_plot <- ggplot(summary_counts, aes(x =Summary, y = Count,  fill = Summary)) +
    geom_bar(stat = "identity", color = "black", width = 0.7) +
    theme_minimal() +
    scale_fill_brewer(palette = "Set2") + 
    labs(
      #title = "Plasmid Pathogenicity Phenotypes",
      #subtitle = p_val_text,
      y = "Number of Genes", 
      x = "Functional Category"
    ) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  # Grouping and counting
  bubble_summary <- filtered_plasmids %>%
    group_by(Specie, Summary) %>%
    summarise(Gene_Count = n(), .groups = 'drop')
  
  # The Plot
  bubble_plot <- ggplot(bubble_summary, aes(x = Specie, y = Summary)) +
    # Use size for the count and color for the category
    geom_point(aes(size = Gene_Count, fill = Summary), shape = 21, color = "black", alpha = 0.8) +
    # Customizing the bubble sizes
    scale_size_continuous(range = c(2, 12), breaks = c(1, 5, 10, 20, 50)) +
    scale_fill_viridis_d(option = "plasma") + # Professional color palette
    theme_light() +
    labs(
      #title = "Plasmid Virulence Reservoir",
      #subtitle = "Size indicates number of genes; Colors represent functional categories",
      x = "Species (PHI-base prediction)",
      y = "Predicted Phenotype",
      size = "Gene Count"
    ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"),
      panel.grid.major = element_line(linetype = "dashed", color = "black"),
      legend.position = "right"
    )

  
#viral_genomes for VOTU prediction 
  
  setwd("C:/Users/Lawal/Desktop/Data/predicted_virus_genomes/vOTU")
  viral_genome=checkv_tables%>% 
    filter(completeness >=95.0)
  viral_genome$Genome2=viral_genome$Genome_name
  fasta=readDNAStringSet("viromes.combined.fa")
  
  names1=gsub("\\.1 .*", ".1", names(fasta))
  names1=gsub("\\.2 .*", ".2", names1)
  names1=gsub(".GC.*", "", names1)
  
  
  names2=gsub("*.*.GC", "GC", names(fasta))
  
  names2=gsub("\\.1.*",".1", gsub( "\\.2.*",".2",names2))
  names(fasta)=paste0( names1,names2)
  
  checkv_ids=paste0(viral_genome$contig_id, viral_genome$Genomefasta)
  
  quality_fasta = fasta[names(fasta) %in% checkv_ids]
  
  #VOTU cluster_identification 
  
  setwd("C:/Users/Lawal/Desktop/Data/predicted_virus_genomes/vOTU")
  
  cluster_table=read_tsv("clusterRes_viromes_cluster.tsv", col_names = c("x1", "x2"))
  graph1=graph_from_data_frame(cluster_table, directed = F)
  cluster1=igraph::components(graph1)
  check1=as.data.frame(cluster1$membership)%>%rownames_to_column(var="Contig")
  clusters_final=check1
  clusters_final$VOTUs=paste0("vOTU", clusters_final$`cluster1$membership`)
  
  cluster_ids=gsub("^.*(GC[AF]_.*)$", "\\1", clusters_final$Contig)
  Genome_ids=gsub("_genomic_virus.*$", "", viral_genome$Genome)
  short_genome_ids=gsub("^(GC[AF]_[0-9]+\\.[0-9]+)_.*$", "\\1", Genome_ids)
  vOTU_Genome=match(cluster_ids, short_genome_ids)
  
  clusters_final$Genome2=Genome_ids[vOTU_Genome]
  
  vOTU_table=full_join(Quality_table,clusters_final, by = "Genome2")
  #numeric_cols=sapply(vOTU_table, is.numeric)
  #vOTU_table[numeric_cols][is.na(vOTU_table[numeric_cols])]=0
  vOTU_tablee=filter(vOTU_table)%>%dcast(VOTUs+Genome2~., value.var = "Genome2", length)%>%
    select(Viral_Count=".", Genome_Count=".", VOTUs, Genome2)
  vOTU_tablee$VOTUs[is.na(vOTU_tablee$VOTUs)]=0

  
  
  