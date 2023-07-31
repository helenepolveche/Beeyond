########################
### 2023-07-31 #########
### H. Polveche ########
########################


###################
### trash tests ###
###################


library(tidyverse)

exons <- read.csv2("../exons_genomiques_bis.csv", header = T)
last_exons <- exons %>% 
  group_by(id_gene) %>% 
  dplyr::mutate(
    first = dplyr::first(pos_sur_gene),
    last = dplyr::last(pos_sur_gene)
  ) %>% 
  filter(pos_sur_gene == last) %>% 
  select(id_gene, last, longueur) %>% 
  ungroup() 


inf50 <- last_exons %>% 
  filter(longueur < 50 )

inf100 <- last_exons %>% 
  filter(longueur < 100 )

resu <- last_exons %>% 
  summarise(mean=mean(longueur), sd = sd(longueur), 
            min = min(longueur), max= max(longueur))
