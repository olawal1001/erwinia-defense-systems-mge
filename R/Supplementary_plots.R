library(ggplot2)
library(vegan)
library(tidyverse)

#Histogram Checkv Histogram 
checkv_plot=ggplot(prediction_table, aes(x = completeness)) + 
  geom_histogram(
    bins = 10, 
    fill = "navyblue",  
    color = "white" 
  )  
ggsave(file = "checkV.png",plot = checkv_plot, width =  10, height = 7, dpi = 600 )
dev.off()
#sorting the virus/scaffold length 
prediction_table$virus_length=prediction_table$length

for (i in 1:nrow(prediction_table)) {
  if (is.na( prediction_table[i,"virus_length"]) == T){
    prediction_table[i,"virus_length"]=prediction_table[i,"length"]
  }else{print("Provirus")}

}

#Histogram of proviral sequences length
prophages=ggplot(prediction_table, aes(x = log10(virus_length))) + 
  geom_histogram(
    bins = 10, 
    fill = "maroon",  
    color = "white" 
  ) 
ggsave(file = "prophages.png",plot = prophages, width =  10, height = 7, dpi = 600 )
dev.off()
#Histogram of quality viral genomes (Completeness >= 95%)

prediction_table2=prediction_table%>%
  filter(completeness >=95)

completeness= ggplot(prediction_table2, aes(x = completeness))+
  geom_histogram(
    bins = 10, 
    fill = "maroon",
    color = "white"
 )
ggsave(file = "completeness.png",plot = completeness, width =  10, height = 7, dpi = 600 )
dev.off()
#Creating plot_data table 
plot_data = full_join(virus_presence_absence, Quality_table , by = "Genome2")%>%
  filter( Completeness>=90&Contamination<=5) %>%filter(!str_detect(Genome2,"MAG"))

#Histogram to visualize quality genomes - 95% genome completeness and <=5% contamination 
checkm2_completeness=ggplot(plot_data, aes(x = Completeness))+
  geom_histogram(
    bins = 10, 
    fill = "maroon",
    color = "white"
  )
ggsave(file = "Genome_completeness.png",plot = checkm2_completeness, width =  10, height = 7, dpi = 600 )
dev.off()
checkm2_contamination=ggplot(plot_data, aes(x = Contamination))+
  geom_histogram(
    bins = 10, 
    fill = "maroon",
    color = "white"
  )
ggsave(file = "Genome_contamination.png",plot = checkm2_contamination, width =  10, height = 7, dpi = 600 )
dev.off()

#updated pcoA plot

defense_finder_table_wide = dcast(filter(defense_finder_tables, Genome2 %in% plot_data$Genome2),
                                  Genome2 ~ type, value.var = "type", length) %>%
  column_to_rownames(var="Genome2")
defense_finder_table_wide[is.na(defense_finder_table_wide)]=0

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

dist1D_final <- dist1D %>%
  filter(Genome2 %in% labels(dist1)) %>%
  filter(!is.na(phage_pr))
dist1_final <- as.dist(as.matrix(dist1)[dist1D_final$Genome2, dist1D_final$Genome2])
adonis2(dist1_final ~ phage_pr, data = dist1D_final, permutations = 999)
write.csv(dist1_final, file = 'PcoA statistics')


ggsave(file = "virus_abundance_pCOA.png",plot = plot2, width =  10, height = 7, dpi = 600 )
dev.off()
