

#plotting an histogram for completeness using the ggplot2 library
library(ggplot2)
ggplot(prediction_table, aes(x = completeness)) + 
  geom_histogram(
    bins = 10, 
    fill = "navyblue",  
    color = "white" 
  )   
#sorting the virus/scaffold length 
prediction_table$virus_length=prediction_table$length

for (i in 1:nrow(prediction_table)) {
  if (is.na( prediction_table[i,"virus_length"]) == T){
    prediction_table[i,"virus_length"]=prediction_table[i,"length"]
  }else{print("Provirus")}

}

#plot for the length of virus against the count of sequences 
ggplot(prediction_table, aes(x = log10(virus_length))) + 
  geom_histogram(
    bins = 10, 
    fill = "maroon",  
    color = "white" 
  ) 

#filtering completeness with a threshold of 95% to get high-quality/complete 
prediction_table$completeness_95=prediction_table$completeness
for (i in 1:nrow(prediction_table)){ 
  if (!is.na(prediction_table[i, "completeness_95"]) & prediction_table[i, "completeness_95"] >=95){
    prediction_table[i, "completeness_95"]= prediction_table[i, "completeness"]
  }
  else 
    prediction_table[i, "completeness_95"] = NA
                      
}

#plot to visualize completeness filtered with the 95% threshold 
ggplot(prediction_table, aes(x = completeness_95))+
  geom_histogram(
    bins = 10, 
    fill = "maroon",
    color = "white"
 )
#Virus presence/absence 
prediction_table$virus_presence=prediction_table$completeness
prediction_table$virus_presence[is.na(prediction_table$completeness)]=0
prediction_table$virus_presence[(prediction_table$completeness)<100]=0
prediction_table$virus_presence[(prediction_table$completeness)!=0]=1

virus_presence_absence=dcast(prediction_table,
                             Genome2~., value.var ="virus_presence", sum)%>%
  select(phage_pr=".", Genome2)


#Creating plot_data table 
plot_data = full_join(virus_presence_absence, Quality_table , by = "Genome2")%>%
  filter( Completeness>=90&Contamination<=5) %>%filter(!str_detect(Genome2,"MAG"))

#plot to visualize completeness filtered with the 95% genome completeness and <=5% contamination 
ggplot(plot_data, aes(x = Completeness))+
  geom_histogram(
    bins = 10, 
    fill = "maroon",
    color = "white"
  )

ggplot(plot_data, aes(x = Contamination))+
  geom_histogram(
    bins = 10, 
    fill = "maroon",
    color = "white"
  )
plot_data$phage_pr[is.na(plot_data$phage_pr)]=0
plot_data$dfpres=plot_data$Frequency
plot_data$dfpres[plot_data$Frequency==0]="Absent" 
plot_data$dfpres[plot_data$Frequency>0]="Present" 

#updated pcoA plot
library(vegan)
library(tidyverse)
defense_finder_table_wide = dcast(filter(defense_finder_tables, Genome2 %in% plot_data$Genome2),
                                  Genome2 ~ type, value.var = "type", length) %>%
  column_to_rownames(var="Genome2")
defense_finder_table_wide[is.na(defense_finder_table_wide)] <- 0

dist1 = vegdist(defense_finder_table_wide+1, method = "aitchison")
dist1B = cmdscale(dist1, k=2, eig=T)
dist1C = scores(dist1B, display = "sites")
dist1D = rownames_to_column(data.frame(dist1C), var="Genome2") %>%
  full_join(Quality_table, by="Genome2") %>%
  full_join(virus_presence_absence, by="Genome2") %>%
  filter(!is.na(Dim1))

plot2 = ggplot(dist1D, aes(x=Dim1, y=Dim2, fill=phage_pr)) +
  geom_point(shape=21, size=3) +
  theme_bw() +
  xlab(paste0("PCoA1: ", round(100*dist1B$eig[1]/sum(dist1B$eig), 2), "%")) +
  ylab(paste0("PCoA2: ", round(100*dist1B$eig[2]/sum(dist1B$eig), 2), "%"))+
  scale_fill_viridis_c()
plot2
dist1D_final <- dist1D %>%
  filter(Genome2 %in% labels(dist1)) %>%
  filter(!is.na(phage_pr))
dist1_final <- as.dist(as.matrix(dist1)[dist1D_final$Genome2, dist1D_final$Genome2])
adonis2(dist1_final ~ phage_pr, data = dist1D_final, permutations = 999)
write.csv(dist1_final, file = 'PcoA statistics')

mge_tables$Genome2=mge_tables$Genome

mge_defense_table = full_join(x = defense_finder_tables,
                              y = mge_tables,
                              by=c("Genome2")) 

mge_plot_data=mge_defense_table%>%
  select(Genome2,genes_count, type)
view(mge_plot_data)

mge_plot_data$Category[is.na(mge_plot_data$Category)]=0
mge_plot_data
dist2D=plot_data%>%
  select(Genome2, Frequency, phage_pr)

Quality_table8 = full_join(x = checkm2_tables,
                           y = counts,
                           by=c("Genome2"))


plot_data8 = full_join(virus_presence_absence, Quality_table8, by = "Genome2")%>%
  filter( Completeness>=90&Contamination<=5) %>%filter(!str_detect(Genome2,"MAG"))

plot_data8$phage_pr[is.na(plot_data8$phage_pr)]=0
filtered_plot_data8=plot_data8[!is.na(plot_data8$Frequency) & !is.na(plot_data8$type), ]
filtered_plot_data8$dfpres=filtered_plot_data8$Frequency
filtered_plot_data8$dfpres[filtered_plot_data8$Frequency==0]="Absent" 
filtered_plot_data8$dfpres[filtered_plot_data8$Frequency>0]="Present" 
filtered_plot_data8$dftype=filtered_plot_data8$type
View(filtered_plot_data8)
plot_data9=filtered_plot_data8%>%
  select(Frequency,dftype, Genome2,dfpres)


phi_tables$Genome2=phi_tables$Genome
phi_defense_table = full_join(x = defense_finder_tables,
                             y = phi_tables,
                             by=c("Genome2")) 



phi_plot_data=phi_defense_table%>%
  select(Genome2, Phenotype, type)

phi_plot=full_join(x =phi_plot_data,
                   y =dist2D, 
                   by=c("Genome2"))

target_phenotypes= c(
  "increased_virulence(hypervirulence)", 
  "reduced_virulence", 
  "plant_avirulence_determinant", 
  "loss_of_pathogenicity", 
  "unaffected_pathogenicity"
)

phi_plot_filtered <- phi_plot %>%
  filter(str_detect(Phenotype, "increased_virulence|avirulence|loss_of_pathogenicity|reduced_virulence|unaffected")) %>%

  mutate(Phenotype_Clean = case_when(
    str_detect(Phenotype, "increased_virulence") ~ "Hypervirulence",
    str_detect(Phenotype, "loss_of_pathogenicity") ~ "Loss of Path.",
    str_detect(Phenotype, "avirulence") ~ "Plant Avirulence",
    TRUE ~ Phenotype
  ))
#phi_plot %>%
  #filter(Phenotype %in% target_phenotypes) %>%
ggplot(phi_plot_filtered, aes(x = Phenotype, y = log10(phage_pr+ 1), fill = Phenotype)) +
  geom_boxplot(outlier.shape =NA, alpha = 0.8, color = "black", size = 0.8) + 
  geom_jitter(aes(color = Phenotype), width = 0.2, alpha = 0.1, size = 0.5) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none" 
) +
  geom_hline(yintercept = 0, linetype ="dashed", alpha =0.5)+
  labs(title = "Pathogen-Host interactions",
       y = "log10(Phage Count + 1)",
       x = "Pathogenicity Phenotype")+
  scale_fill_brewer(palette = "Set2") +
  scale_color_brewer(palette = "Set2")