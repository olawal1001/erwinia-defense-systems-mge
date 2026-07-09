#library and packages installation

library(readr)
library(ggpubr)
library(ggplot2)
library(reshape2)
library(stringi)
library(dplyr)
library(tidyr)
library(stringr)

#set working directory to folder that contained the data 
setwd("C:/Users/Lawal/Desktop/FINAL_CONCATENATED_RESULTS/CheckV")

#make a list from the file in the  working  directory
#The recursive function, if TRUE list all directories including all subdirectories; if false, returns only the main directory in the specified working directory/path. 
#list1= list.dirs(recursive = F)
list1=list.files(path = ".", pattern = "quality_summary.tsv", recursive = T)

#CHECKV

#creating a table from list
#paste0() is a function used to concatenate/combine strings without any separators (" ", ;) between them 

checkv_tables=list()
for (i in 1:length(list1)){
file1= read_table(paste0(list1[i]))
file1$Genome=paste0(list1[i])
checkv_tables=rbind(checkv_tables, file1)  
print(paste0(i))
}
#Generating a data frame from a table 

df=as.data.frame(checkv_tables)
#data cleaning, removing separators 
df$Genome= gsub("1_.*.*","1", gsub("CheckV.","",df$Genome))

#save csv file locally, writing data to local computer 
write.csv(df, file = "CheckVresultsII.csv")

checkv_tables$Genome2 = gsub("_genomic_virus*.*", "",
                             gsub("CheckV.","",checkv_tables$Genome))

setwd("C:/Users/Lawal/Desktop/FINAL_CONCATENATED_RESULTS/CheckM2")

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

setwd("C:/Users/Lawal/Desktop/FINAL_CONCATENATED_RESULTS/DefenseFinder")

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

setwd("C:/Users/Lawal/Desktop/FINAL_CONCATENATED_RESULTS/geNomad")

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

Genomad_tables$Kingdom = Genomad_tables$taxonomy

names(Genomad_tables)

Genomad_tables <- Genomad_tables%>%
  separate(Kingdom,
           into = c("Kingdom","Phylum","Class","Order","Family","Genus","Species"),
           sep = ";", fill = "right", extra = "merge")
names(Genomad_tables)

write.csv(df, file = 'Genomadresults.csv')

#to view a table/dataset/dataframe 
View(Genomad_tables)


#to list the names of column in a data frame
colnames(Genomad_tables)
colnames(checkv_tables)

checkv_tables= select(checkv_tables, completeness, seq_name=contig_id, Genome2)


#Merging tables by a full join, c is column 
prediction_table = full_join(x = Genomad_tables,
                         y = checkv_tables,
by=c("Genome2", "seq_name")) 

#make prediction_table a dataframe 
df=as.data.frame(prediction_table)

colnames(prediction_table)

#plotting an histogram using the ggplot2 library
library(ggplot2)
ggplot(prediction_table, aes(x = completeness)) + 
  geom_histogram(
    bins = 10, 
    fill = "navyblue",  
    color = "white" 
  ) 
#sorting the virus length 
prediction_table$virus_length=prediction_table$length

for (i in 1:nrow(prediction_table)) {
  if (is.na( prediction_table[i,"virus_length"]) == T){
    prediction_table[i,"virus_length"]=prediction_table[i,"length"]
  }else{print("Provirus")}

}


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

ggplot(prediction_table, aes(x = completeness_95))+
  geom_histogram(
    bins = 10, 
    fill = "darkblue",
    color = "white"
 )
#creating the complete_Genomes table from the checkm2 table with unique Genomes and no duplicates (count =525)
complete_Genomes=data.frame(Genome2=unique(checkm2_tables$Genome2))

#creating the counts table from the defense_finder_tables
counts=as.data.frame(table(defense_finder_tables$Genome2))

#obtaining the number of defense systems each genome has in the frequency column
names(counts) <- c("Genome2", "Frequency")

#merging the complete_Genomes table to the counts table (unique_counts) to include the genomes with no defense systems 
unique_counts=merge(complete_Genomes, counts, 
                  by ="Genome2", all.x = TRUE)
#making the frequency of the genomes with no defense systems to be 0 instead of NA 
unique_counts$Frequency[is.na(unique_counts$Frequency)]=0


#creating the quality table from a full join of the checkm2 table and the unique_counts table
Quality_table = full_join(x = checkm2_tables,
                          y = unique_counts,
                          by=c("Genome2")) 
#making sure of no NA values
Quality_table$Frequency[is.na(Quality_table$Frequency)]=0
View(Quality_table)

#filtering the quality table by completeness >=95% and contamination <=5%
Quality_table2=filter(Quality_table, Completeness>=95&Contamination<=5) 

#CAS Defense System
defense_finder_tables2=filter(defense_finder_tables, type=="Cas")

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
plot_data$phage_pr[is.na(plot_data$phage_pr)]=0
plot_data$dfpres=plot_data$Frequency
plot_data$dfpres[plot_data$Frequency==0]="Absent" 
plot_data$dfpres[plot_data$Frequency>0]="Present" 

#Box_plot 
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= log10(phage_pr+1))) + geom_boxplot()
ggplot(plot_data, aes(phage_pr, y = Frequency )) + geom_jitter()+stat_cor(method = "spearman")
ggplot(plot_data, aes( fill = as.character(dfpres), x= (phage_pr))) + geom_density()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr))) + geom_violin()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= log10(phage_pr+1))) + geom_violin()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= log10(phage_pr+1))) + geom_jitter(shape=21, size=2, position =position_jitterdodge(dodge.width = 1))+
  geom_boxplot(alpha=0.5,position = position_dodge(width = 1))+stat_pwc()+coord_flip()

 #DND Defense system 

defense_finder_tables3=filter(defense_finder_tables, type=="Dnd")
#creating the counts table from the defense_finder_tables
counts=as.data.frame(table(defense_finder_tables3$Genome2))

#obtaining the number of defense systems each genome has in the frequency column
names(counts) <- c("Genome2", "Frequency")


#merging the complete_Genomes table to the counts table (unique_counts) to include the genomes with no defense systems 
unique_counts=merge(complete_Genomes, unique_counts, 
                    by ="Genome2", all.x = TRUE)

unique_counts$Frequency[is.na(unique_counts$Frequency)]=0

Quality_table3 = full_join(x = checkm2_tables,
                          y = unique_counts,
                          
                          by=c("Genome2")) 

Quality_table3$Frequency[is.na(Quality_table$Frequency)]=0
View(Quality_table3)

prediction_table$virus_presence=prediction_table$completeness
prediction_table$virus_presence[is.na(prediction_table$completeness)]=0
prediction_table$virus_presence[(prediction_table$completeness)<100]=0
prediction_table$virus_presence[(prediction_table$completeness)!=0]=1

virus_presence_absence=dcast(prediction_table,
                             Genome2~., value.var ="virus_presence", sum)%>%
  select(phage_pr=".", Genome2)

plot_data = full_join(virus_presence_absence, Quality_table3 , by = "Genome2")%>%
  filter( Completeness>=90&Contamination<=5) %>%filter(!str_detect(Genome2,"MAG"))
plot_data$phage_pr[is.na(plot_data$phage_pr)]=0
plot_data$dfpres=plot_data$Frequency
plot_data$dfpres[plot_data$Frequency==0]="Absent" 
plot_data$dfpres[plot_data$Frequency>0]="Present" 

ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr+1))) + geom_boxplot()
ggplot(plot_data, aes(phage_pr, y = Frequency )) + geom_point()+stat_cor(method = "spearman")
ggplot(plot_data, aes( fill = as.character(dfpres), x= (phage_pr))) + geom_density()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr))) + geom_violin()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= log10(phage_pr+1))) + geom_violin()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr))) + geom_violin()

#Mok-Hok-Sok Defense system 

defense_finder_tables4=filter(defense_finder_tables, type=="Mok_Hok_Sok")
#creating the counts table from the defense_finder_tables
counts=as.data.frame(table(defense_finder_tables4$Genome2))

#obtaining the number of defense systems each genome has in the frequency column
names(counts) <- c("Genome2", "Frequency")

#merging the complete_Genomes table to the counts table (unique_counts) to include the genomes with no defense systems 
unique_counts=merge(complete_Genomes, unique_counts, 
                    by ="Genome2", all.x = TRUE)

Quality_table = full_join(x = checkm2_tables,
                          y = unique_counts,
                          
                          by=c("Genome2")) 

Quality_table$Frequency[is.na(Quality_table$Frequency)]=0
View(Quality_table)

prediction_table$virus_presence=prediction_table$completeness
prediction_table$virus_presence[is.na(prediction_table$completeness)]=0
prediction_table$virus_presence[(prediction_table$completeness)<100]=0
prediction_table$virus_presence[(prediction_table$completeness)!=0]=1

virus_presence_absence=dcast(prediction_table,
                             Genome2~., value.var ="virus_presence", sum)%>%
  select(phage_pr=".", Genome2)

plot_data = full_join(virus_presence_absence, Quality_table , by = "Genome2")%>%
  filter( Completeness>=90&Contamination<=5) %>%filter(!str_detect(Genome2,"MAG"))
plot_data$phage_pr[is.na(plot_data$phage_pr)]=0
plot_data$dfpres=plot_data$Frequency
plot_data$dfpres[plot_data$Frequency==0]="Absent" 
plot_data$dfpres[plot_data$Frequency>0]="Present" 

ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr+1))) + geom_boxplot()
ggplot(plot_data, aes(phage_pr, y = Frequency )) + geom_point()+stat_cor(method = "spearman")

ggplot(plot_data, aes( fill = as.character(dfpres), x= (phage_pr))) + geom_density()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr))) + geom_violin()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= log10(phage_pr+1))) + geom_violin()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr))) + geom_violin()

#Prometheus Defense system 

defense_finder_tables5=filter(defense_finder_tables, type=="Prometheus")
#creating the counts table from the defense_finder_tables
counts=as.data.frame(table(defense_finder_tables5$Genome2))

#obtaining the number of defense systems each genome has in the frequency column
names(counts) <- c("Genome2", "Frequency")

#merging the complete_Genomes table to the counts table (unique_counts) to include the genomes with no defense systems 
unique_counts=merge(complete_Genomes, unique_counts, 
                    by ="Genome2", all.x = TRUE)

Quality_table = full_join(x = checkm2_tables,
                          y = unique_counts,
                          
                          by=c("Genome2")) 

Quality_table$Frequency[is.na(Quality_table$Frequency)]=0
View(Quality_table)

prediction_table$virus_presence=prediction_table$completeness
prediction_table$virus_presence[is.na(prediction_table$completeness)]=0
prediction_table$virus_presence[(prediction_table$completeness)<100]=0
prediction_table$virus_presence[(prediction_table$completeness)!=0]=1

virus_presence_absence=dcast(prediction_table,
                             Genome2~., value.var ="virus_presence", sum)%>%
  select(phage_pr=".", Genome2)

plot_data = full_join(virus_presence_absence, Quality_table , by = "Genome2")%>%
  filter( Completeness>=90&Contamination<=5) %>%filter(!str_detect(Genome2,"MAG"))
plot_data$phage_pr[is.na(plot_data$phage_pr)]=0
plot_data$dfpres=plot_data$Frequency
plot_data$dfpres[plot_data$Frequency==0]="Absent" 
plot_data$dfpres[plot_data$Frequency>0]="Present" 

ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr+1))) + geom_boxplot()
ggplot(plot_data, aes(phage_pr, y = Frequency )) + geom_point()+stat_cor(method = "spearman")
ggplot(plot_data, aes( fill = as.character(dfpres), x= (phage_pr))) + geom_density()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr))) + geom_violin()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= log10(phage_pr+1))) + geom_violin()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr))) + geom_violin()

#Retron Defense system 

defense_finder_tables6=filter(defense_finder_tables, type=="Retron")
#creating the counts table from the defense_finder_tables
counts=as.data.frame(table(defense_finder_tables6$Genome2))

#obtaining the number of defense systems each genome has in the frequency column
names(counts) <- c("Genome2", "Frequency")

#merging the complete_Genomes table to the counts table (unique_counts) to include the genomes with no defense systems 
unique_counts=merge(complete_Genomes, unique_counts, 
                    by ="Genome2", all.x = TRUE)

Quality_table = full_join(x = checkm2_tables,
                          y = unique_counts,
                          
                          by=c("Genome2")) 

Quality_table$Frequency[is.na(Quality_table$Frequency)]=0
View(Quality_table)

prediction_table$virus_presence=prediction_table$completeness
prediction_table$virus_presence[is.na(prediction_table$completeness)]=0
prediction_table$virus_presence[(prediction_table$completeness)<100]=0
prediction_table$virus_presence[(prediction_table$completeness)!=0]=1

virus_presence_absence=dcast(prediction_table,
                             Genome2~., value.var ="virus_presence", sum)%>%
  select(phage_pr=".", Genome2)

plot_data = full_join(virus_presence_absence, Quality_table , by = "Genome2")%>%
  filter( Completeness>=90&Contamination<=5) %>%filter(!str_detect(Genome2,"MAG"))
plot_data$phage_pr[is.na(plot_data$phage_pr)]=0
plot_data$dfpres=plot_data$Frequency
plot_data$dfpres[plot_data$Frequency==0]="Absent" 
plot_data$dfpres[plot_data$Frequency>0]="Present" 

ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr+1))) + geom_boxplot()
ggplot(plot_data, aes(phage_pr, y = Frequency )) + geom_point()+stat_cor(method = "spearman")
ggplot(plot_data, aes( fill = as.character(dfpres), x= (phage_pr))) + geom_density()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr))) + geom_violin()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= log10(phage_pr+1))) + geom_violin()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr))) + geom_violin()

#RM Defense system 

defense_finder_tables7=filter(defense_finder_tables, type=="RM")
#creating the counts table from the defense_finder_tables
counts=as.data.frame(table(defense_finder_tables7$Genome2))

#obtaining the number of defense systems each genome has in the frequency column
names(counts) <- c("Genome2", "Frequency")

#merging the complete_Genomes table to the counts table (unique_counts) to include the genomes with no defense systems 
unique_counts=merge(complete_Genomes, unique_counts, 
                    by ="Genome2", all.x = TRUE)

Quality_table = full_join(x = checkm2_tables,
                          y = unique_counts,
                          
                          by=c("Genome2")) 

Quality_table$Frequency[is.na(Quality_table$Frequency)]=0
View(Quality_table)

prediction_table$virus_presence=prediction_table$completeness
prediction_table$virus_presence[is.na(prediction_table$completeness)]=0
prediction_table$virus_presence[(prediction_table$completeness)<100]=0
prediction_table$virus_presence[(prediction_table$completeness)!=0]=1

virus_presence_absence=dcast(prediction_table,
                             Genome2~., value.var ="virus_presence", sum)%>%
  select(phage_pr=".", Genome2)

plot_data = full_join(virus_presence_absence, Quality_table , by = "Genome2")%>%
  filter( Completeness>=90&Contamination<=5) %>%filter(!str_detect(Genome2,"MAG"))
plot_data$phage_pr[is.na(plot_data$phage_pr)]=0
plot_data$dfpres=plot_data$Frequency
plot_data$dfpres[plot_data$Frequency==0]="Absent" 
plot_data$dfpres[plot_data$Frequency>0]="Present" 

ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr+1))) + geom_boxplot()
ggplot(plot_data, aes(phage_pr, y = Frequency )) + geom_point()+stat_cor(method = "spearman")
ggplot(plot_data, aes( fill = as.character(dfpres), x= (phage_pr))) + geom_density()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr))) + geom_violin()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= log10(phage_pr+1))) + geom_violin()
ggplot(plot_data, aes(x="", fill = as.character(dfpres), y= (phage_pr))) + geom_violin()

#PcoA plot
library(tidyverse)
defense_finder_table_wide = dcast(filter(defense_finder_tables, Genome2 %in% plot_data$Genome2),
                                  Genome2 ~ type, value.var = "type", length) %>%
  column_to_rownames(var="Genome2")
library(vegan)
defense_finder_table_wide[is.na(defense_finder_table_wide)] <- 0
common_genomes=intersect(plot_data$Genome2, rownames(defense_finder_table_wide))
defense_finder_table_wide=defense_finder_table_wide[common_genomes, ]
dist1=vegdist(defense_finder_table_wide,
              method = "jaccard")
dist1B=cmdscale(dist1, k=2, eig=T)

dist1C=scores(dist1B, display = "sites")
dist1D=rownames_to_column(data.frame( dist1C), var="Genome2")%>%full_join(Quality_table)%>%
  full_join(virus_presence_absence, by="Genome2")%>%filter(Dim1!="NA")
dist1E= dist1D %>%
  filter(Genome2 %in% labels(dist1)) %>%
  filter(!is.na(phage_pr))
dist1F=as.dist(as.matrix(dist1)[dist1E$Genome2, dist1E$Genome2])

plot2= ggplot(dist1D, aes(x=Dim1, y=Dim2, fill=(phage_pr)))+geom_point(shape=21, size=3)+
  theme_bw()+xlab(paste0( "PCoA1: ",round(100*dist1B$eig[1]/sum(dist1B$eig),2), "%"  ))+
  ylab(paste0( "PCoA1: ",round(100*dist1B$eig[2]/sum(dist1B$eig),2), "%"  ))+
  scale_fill_distiller(palette = "Set1")
plot2      
#Permanova stats 
adonis2(dist1F~dist1E$phage_pr, permutations = 999 )


#updated pcoA plot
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

#Loop for different stat testing 
defense_types= c("Cas", "Dnd", "Mok_Hok_Sok", "Prometheus", "Retron", "RM")
stats_results=data.frame()
for (sys in defense_types) {
  current
}

#Defense systems plot 
defense_finder_tables8=filter(defense_finder_tables,
                              type%in%c("RM", "Retron", "Prometheus", "Mok_Hok_Sok", "Dnd", "Cas" ))
counts=as.data.frame(table(defense_finder_tables8$Genome2, defense_finder_tables8$type))
names(counts) <- c("Genome2", "type", "Frequency")
#unique_counts=merge(complete_Genomes, counts, 
                   # by ="Genome2", all.x = TRUE)
#filtered_counts=counts[counts$Freq !=0, ]
#names(filtered_counts) <- c("Genome2", "type", "Frequency")
#unique_counts$type = as.character(unique_counts$type)
#unique_counts$type[is.na(unique_counts$type)]=0

Quality_table8 = full_join(x = checkm2_tables,
                          y = counts,
                          by=c("Genome2"))

View(Quality_table8)

prediction_table$virus_presence=prediction_table$completeness
prediction_table$virus_presence[is.na(prediction_table$completeness)]=0
prediction_table$virus_presence[(prediction_table$completeness)<100]=0
prediction_table$virus_presence[(prediction_table$completeness)!=0]=1

virus_presence_absence=dcast(prediction_table,
                             Genome2~., value.var ="virus_presence", sum)%>%
  select(phage_pr=".", Genome2)

plot_data8 = full_join(virus_presence_absence, Quality_table8, by = "Genome2")%>%
  filter( Completeness>=90&Contamination<=5) %>%filter(!str_detect(Genome2,"MAG"))
plot_data8$phage_pr[is.na(plot_data8$phage_pr)]=0
#filtered_plot_data8=plot_data8[!is.na(plot_data8$Frequency) & !is.na(plot_data8$type), ]
#filtered_plot_data8$dfpres=filtered_plot_data8$Frequency
#filtered_plot_data8$dfpres[filtered_plot_data8$Frequency==0]="Absent" 
#filtered_plot_data8$dfpres[filtered_plot_data8$Frequency>0]="Present" 
#filtered_plot_data8$dftype=filtered_plot_data8$type

#ggplot(filtered_plot_data8, aes(x=log10(phage_pr+1), fill = df$pres, y =df$type )) + geom_boxplot(outlier.shape = NA) 
#+ geom_jitter(position=position_jitter(0.2), alpha = 0.4) 
 

#colnames(filtered_plot_data8)

plot_data8$presence=plot_data8$Frequency
plot_data8$presence[plot_data8$Frequency==0]="Absent" 
plot_data8$presence[plot_data8$Frequency>0]="Present" 
#plot_data8$type=plot_data8$type


plot_data_all=plot_data8 %>%
  filter(type %in% c("Cas", "Dnd", "Mok_Hok_Sok", "Prometheus", "Retron", "RM"))

#main multidefense plot
ggplot(plot_data_all, aes(x = log10(phage_pr + 1), y = type, fill = factor(presence))) + 
  geom_boxplot(outlier.shape = NA) + 
  geom_jitter(position = position_jitterdodge(jitter.height = 0.2), alpha = 0.4) + stat_compare_means(
    method = "wilcox.test", 
    label = "p.signif",
    group.by="presence",
    hide.ns = TRUE,
  ) + 
  labs(
    x = expression(log[10] * (Phage ~ Count + 1)),
    y = "Defense System Type",
    fill = "Presence"
  ) +
  theme_classic() +
  scale_fill_brewer(palette = "Set3")

#variant multidefense plot 
ggplot(plot_data_all, aes(x = log10(phage_pr + 1), y = presence, fill = factor(presence))) + 
  geom_boxplot(outlier.shape = NA) + 
  geom_jitter(position = position_jitter(height = 0.1), alpha = 0.4) +
  # Use 'type' for the faceting now
  facet_grid(type ~ .) + 
  # Compare based on the 'presence' column
  stat_compare_means(
    method = "wilcox.test", 
    label = "p.signif",
    hide.ns = TRUE
  ) +
  theme_classic() +
  theme(strip.text.y = element_text(angle = 0)) +
  labs(
    x = expression(log[10] * (Phage ~ Count + 1)), 
    y = "Virus Presence ", 
    fill = ""
  )
#P-value calculation
stats_significance=plot_data_all %>%
  group_by(type) %>%
  summarise(
    p_value = wilcox.test(phage_pr ~ presence)$p.value,
    .groups = 'drop'
  )

# View statistical significance 
print(stats_significance)

setwd("C:/Users/Lawal/Desktop/Diamond/Diamond")

listP=list.files(path = ".", pattern = "genomic_prots.tsv", recursive = F)

#DIAMOND

#creating a table from list
#paste0() is a function used to concatenate/combine strings without any separators (" ", ;) between them 

col_names=c("qseqid","sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore")

diamond_tables=list()
for (i in 1:length(listP)){
  file1= read_tsv(listP[i], col_names = col_names)
  file1$Genome=paste0(listP[i])
  diamond_tables=rbind(diamond_tables, file1)  
  print(paste0(i))
}
#Generating a data frame from a table 

df=as.data.frame(diamond_tables)
#data cleaning, removing separators 
diamond_tables$Genome = gsub("_genomic_prots.tsv","",diamond_tables$Genome)

#MOBILE GENETIC ELEMENTS (MGE)
setwd("C:/Users/Lawal/Desktop/Results")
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
 #data cleaning, removing separators 
mge_tables$Genome = gsub("_genomic_prots.faa.tsv","",mge_tables$Genome)
View(mge_tables)

mge_tables <- mge_tables%>%
  separate(`sseqid`,
           into = c("mobileOG ID","Gene","Accession Number","Category","Initiation","Copy"),
           sep = "\\|", fill = "right", extra = "merge")

mge_tables$Genome2=mge_tables$Genome

mge_defense_table = full_join(x = defense_finder_tables,
                             y = mge_tables,
                             by=c("Genome2")) 

mge_plot_data=mge_defense_table%>%
  select(Genome2, Category, type)

mge_plot_data$Category[is.na(mge_plot_data$Category)]=0
mge_plot_data
dist2D=plot_data%>%
  select(Genome2, Frequency, phage_pr)

plot_data9=plot_data8%>%
  select(Frequency, Genome2,type,presence)


mge_plot_boxplot=full_join(x =mge_plot_data,
                          y =plot_data9, 
                          by=c("Genome2", "type"))
mge_plot=full_join(x =mge_plot_boxplot,
                   y =dist2D, 
                   by=c("Genome2", "Frequency"))
mge_plot=mge_plot%>%
  filter(!str_detect(Category, "phage"))
  #mutate(Category = as.factor(Category))


#ggplot(mge_plot, aes(x="type", fill = as.character(presence), y= Category + geom_boxplot())
       
#ggplot(mge_plot, aes(x=Category, y= log10(phage_pr+1), fill =Category + geom_boxplot()))
ggplot(mge_plot, aes(x = Category, y = log10(phage_pr+ 1), fill = Category)) +
  geom_boxplot(outlier.shape =NA, alpha = 0.8, color = "black", size = 0.8) + 
  geom_jitter(aes(color = Category), width = 0.2, alpha = 0.1, size = 0.5) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  geom_hline(yintercept = 0, linetype ="dashed", alpha =0.5)+
  labs(title = " Mobile Genetic Elements",
       y = "log10(Phage Count + 1)")
   

ggplot(mge_plot, aes(x = Frequency, y = log10(phage_pr + 1), color = Category)) +
  geom_jitter(alpha = 0.4) +
  geom_smooth(method = "lm", se = FALSE) +
  facet_wrap(~Category) +
  theme_bw() +
  labs(title = "MGEs Defense System Investment vs. Phage Load",
       x = "Number of Defense Systems (Frequency)",
       y = "log10(Phage Count + 1)")



#PATHOGEN-HOST INTERACTIONS
setwd("C:/Users/Lawal/Desktop/PHI")
listP=list.files(path = ".", pattern = "genomic_prots.faa.tsv", recursive = F)
col_names=c("qseqid","sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore")

phi_tables=list()
for (i in 1:length(listP)){
  file1= read_tsv(listP[i],  col_names = col_names)
  file1$Genome=paste0(listP[i])
  phi_tables=rbind(phi_tables, file1)  
  print(paste0(i))
}

df=as.data.frame(phi_tables)
#data cleaning, removing separators 
phi_tables$Genome = gsub("_genomic_prots.faa.tsv","",phi_tables$Genome)
View(phi_tables)

phi_tables <- phi_tables%>%
  separate(`sseqid`,
           into = c("UniprotID","Accession","Gene","Hostcode","Specie","Phenotype"),
           sep = "#", fill = "right", extra = "merge")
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