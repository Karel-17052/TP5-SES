## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(message = FALSE, warning = FALSE, fig.width = 8, fig.height = 5.5)


## ----preparation--------------------------------------------------------------
library(sf)
library(spdep)
library(tidyverse)
racine <- normalizePath(getwd(), winslash = "/")
while (!dir.exists(file.path(racine, "03_donnees"))) {
  parent <- dirname(racine)
  if (parent == racine) stop("Ouvrez ce fichier depuis le dossier du cours (SEP) ou l'un de ses sous-dossiers.")
  racine <- parent
}
don <- file.path(racine, "03_donnees")
dir.create("sorties", showWarnings = FALSE)
dep <- st_transform(st_read(file.path(don, "senegal_indicateurs.gpkg"), "departements", quiet = TRUE), 32628)
coords <- st_coordinates(st_centroid(st_geometry(dep)))     # mètres, UTM 28 N


## ----contiguite---------------------------------------------------------------
# À FAIRE : Construire les listes de voisins reine (queen = TRUE) et tour (queen = FALSE)
nb_reine <- poly2nb(dep, queen = TRUE) #poly2nb prend en argument un objet sf dont il utilise la géométrie
nb_reine

#Tour (rook) : deux polygones sont voisins s'ils partagent une frontière commune (un segment de longueur > 0)
#Reine (queen) : deux polygones sont voisins s'ils partagent une frontière OU simplement un sommet (un point).

#Number of nonzero links: 194
#C'est le nombre total de liens de voisinage, comptés dans les deux sens. Si A est voisin de B, on compte A→B et B→A. Cela fait donc 194 / 2 = 97 paires de départements voisins.

#Matrice de contiguité
#Règle de remplissage :
  
#  w_ij = 1 si les départements i et j sont voisins (selon le critère reine ou tour choisi)
#w_ij = 0 sinon

#Deux conventions importantes :
  
#  La diagonale est nulle : w_ii = 0. Un département n'est pas son propre voisin.
#La matrice est symétrique : si i est voisin de j, alors j est voisin de i, donc w_ij = w_ji.

summary(nb_reine)
nb_tour <- poly2nb(dep, queen = F)
nb_tour

diff <- diffnb(nb_reine, nb_tour)
diff
plot(st_geometry(dep), border = "grey70")
plot(nb_reine, coords, add = TRUE, col = "red", pch = 19, cex = 0.5)
plot(nb_tour,  coords, add = TRUE, col = "blue", lty = 2)

# À FAIRE : Comparer le nombre total de liens et le nombre moyen de voisins des deux définitions
#en tour, il y a 94 liens contre 96 en reine
#le nbre moyen de voisins en reine est plus élevé qu'en tour 


## ----graphe-------------------------------------------------------------------
plot(st_geometry(dep), border = "grey70")
# À FAIRE : Superposer le graphe de contiguïté reine (plot.nb) aux départements
plot(nb_reine, coords, add = TRUE, col = "red", pch = 19, cex = 0.5)
title("Graphe de contiguïté reine")


## ----ordre--------------------------------------------------------------------
# À FAIRE : Construire les voisins d'ordre 2 (nblag) et compter leurs liens
#les voisins d'ordre 2 de A sont les voisins des voisins de A hormis A et les voisins de 1er ordre (les voisins directs) 
nb_lag <- nblag(nb_reine, maxlag = 2)
nb_ordre1 <- nb_lag[[1]]   # identique à nb_reine
nb_ordre2 <- nb_lag[[2]]   # voisins strictement d'ordre 2
nb_ordre2

#nb_dist est un objet de classe nb : une liste de 46 éléments (un par département, dans l'ordre de dep). Chaque élément est un vecteur d'entiers contenant les numéros de ligne des départements voisins.


# Dans nb_ordre2, un lien (i, j) existe donc si et seulement si la distance en sauts entre i et j vaut exactement 2.

plot(st_geometry(dep), border = "grey70")
plot(nb_ordre2, coords, add = TRUE, col = "red", pch = 19, cex = 0.5)


## ----standardiser-------------------------------------------------------------
# À FAIRE : Construire W standardisée en ligne (style "W") et W binaire (style "B")
W_stand <- nb2mat(nb_reine, style = "W", zero.policy = TRUE)   
W_bin <- nb2mat(nb_reine, style = "B", zero.policy = TRUE)   

# À FAIRE : Vérifier que chaque ligne de W standardisée somme à 1 (listw2mat)
ligne_W_stand <- rowSums(W_stand)
min(ligne_W_stand)
max(ligne_W_stand)
sum(W_stand) # 46 car chaque ligne somme à 1
## ----distance-----------------------------------------------------------------
# À FAIRE : Calculer le plus petit seuil qui donne au moins un voisin à chaque département (max des distances au 1er voisin)
#Plus proche voisin de chaque département (k = 1)
knn1 <- knearneigh(coords, k = 1) # cherche, pour chacun des 46 centroïdes, le centroïde le plus proche.Il renvoie un objet knn
nb_k1 <- knn2nb(knn1) #on convertis l'objetc knn en objet nb pour pouvoir utiliser les fonction de spdep


st_crs(dep) # EPSG:32628
#Distance de chaque département à son plus proche voisin (en mètres)
dist1 <- unlist(nbdists(nb_k1, coords))  #nbdists calcule la distance euclidienne entre un département et son plus proche voisin
summary(dist1)

# Seuil minimal : la plus grande de ces distances
seuil <- max(dist1)
seuil


# À FAIRE : Construire les voisins à moins de ce seuil (dnearneigh)
# Voisins : tous les départements dont le centroïde est à moins de `seuil` mètres
nb_dist <- dnearneigh(coords, d1 = 0, d2 = seuil + 1)

nb_dist
summary(card(nb_dist))
#card() donne le nombre de voisins de chaque département

## ----knn----------------------------------------------------------------------
# À FAIRE : Construire les 4 plus proches voisins, compter les liens non réciproques, puis symétriser
knn4 <- knearneigh(coords, k = 4) # cherche, pour chacun des 46 centroïdes, les 4 centroïde les plus proche.Il renvoie un objet knn. renvoie, pour chaque département, ses 4 centroïdes les plus proches. Le total est donc exactement 46 × 4 = 184 liens, avec exactement 4 voisins par département.
nb_k4 <- knn2nb(knn4) #on convertis l'objetc knn en objet nb pour pouvoir utiliser les fonction de spdep
# 2. Liens non réciproques
is.symmetric.nb(nb_k4)                  # FALSE 

W4 <- nb2mat(nb_k4, style = "B", zero.policy = TRUE)
n_non_rec <- sum(W4 == 1 & t(W4) == 0)  # liens i -> j sans j -> i
n_non_rec
n_non_rec / sum(W4)                     # part des liens non réciproques

#Symétrisation
nb_k4_sym <- make.sym.nb(nb_k4)
# make.sym.nb() : Pour chaque lien i → j présent dans nb_k4, elle vérifie que j → i existe aussi. Si ce n'est pas le cas, elle ajoute le lien manquant. Rien n'est supprimé.
#elle rajoute les liens non réciproques
nb_k4_sym

is.symmetric.nb(nb_k4_sym)              # TRUE
sum(card(nb_k4_sym))                    # = 184 + n_non_rec
summary(card(nb_k4_sym))


## ----delaunay-----------------------------------------------------------------
# À FAIRE : Construire le graphe de Delaunay sur les centroïdes (tri2nb)
#la triangulation de Delaunay consiste à relier tous les centroïdes par des
#triangle de sorte que le cercle circonscrit au triangle ne comporte aucun 
#autre centroïde
#deux régions sont voisines si elles partagent un côté de triangle

nb_del <- tri2nb(coords)

nb_del
summary(card(nb_del))
is.symmetric.nb(nb_del)       

# Visualisation
plot(st_geometry(dep), border = "grey70")
plot(nb_del, coords, add = TRUE, col = "darkgreen", pch = 19, cex = 0.5)



## ----comparaison--------------------------------------------------------------
liste <- list(reine = nb_reine, tour = nb_tour, distance = nb_dist, knn4 = nb_k4, delaunay = nb_del)
# À FAIRE : Construire un tableau : liens, voisins moyens, minimum, maximum, symétrie, pour chaque matrice

comparaison <- sapply(liste,function(nb) c(liens = sum(card(nb)), voisins_moyens = mean(card(nb)), minimum=min(card(nb)),maximum=max(card(nb)),symétrie=is.symmetric.nb(nb)))
comparaison


## ----graphes, fig.width = 10, fig.height = 7----------------------------------
par(mfrow = c(2, 2), mar = c(1, 1, 2, 1))
for (n in c("reine", "tour", "distance", "knn4", "delaunay")) {
  plot(st_geometry(dep), border = "grey80", main = n)
  plot(liste[[n]], coords, add = TRUE, col = "#003F60", cex = 0.4)
}
par(mfrow = c(1, 1))


## ----diagnostics, fig.height = 4----------------------------------------------
par(mfrow = c(1, 2))
# À FAIRE : Tracer le nombre de départements par nombre de voisins (barplot de table(card)), puis l'histogramme
nb <- nb_reine          # nb_tour, nb_dist, nb_del...
nv <- card(nb)          # nombre de voisins par département

# 1. Barplot : nombre de départements pour chaque nombre de voisins
barplot(table(nv),
        col = "steelblue", border = "white",
        main = "Départements par nombre de voisins",
        xlab = "Nombre de voisins", ylab = "Nombre de départements")

# 2. Histogramme de la même variable
hist(nv,
     breaks = seq(min(nv) - 0.5, max(nv) + 0.5, by = 1),
     col = "steelblue", border = "white",
     main = "Histogramme du nombre de voisins",
     xlab = "Nombre de voisins", ylab = "Effectif")

par(mfrow = c(1, 1))    # rétablit l'affichage normal


## ----lag----------------------------------------------------------------------
# À FAIRE : Calculer Wy pour le temps d'accès à pied (lag.listw, W standardisée)
# Matrice de poids standardisée en ligne contiguïté reine
lw <- nb2listw(nb_reine, style = "W", zero.policy = TRUE)

# Variable : temps d'accès à pied (adaptez le nom de la colonne)
y <- dep$acces_pied_min

#moyenne du temps d'accès des voisins
Wy <- lag.listw(lw, y, zero.policy = TRUE)
#Un vecteur de 46 valeurs. Pour le département i :
#  Wy_i = (1 / n_i) × somme des y_j sur les voisins j de i
#C'est la moyenne du temps d'accès à pied des départements voisins, sans compter i lui-même. 
#Elle est dans la même unité que y 


# Ajout dans la table et inspection
dep$lag_acces <- Wy
summary(cbind(y, Wy))
#en moyenne, quand on est dans une région donnée, le temps d'accès à l'hôpital 
#le plus proche d'une autre région est plus grand que celui à l'intérieur
#de la région. Quand on regarde 


bornes <- quantile(dep$acces_pied_min, seq(0, 1, 0.2))
par(mfrow = c(1, 2), mar = c(1, 1, 2, 1))
plot(dep["acces_pied_min"], breaks = bornes, pal = hcl.colors(5, "PuBu", rev = TRUE), main = "y", key.pos = NULL, reset = FALSE)
plot(dep["lag_acces"], breaks = bornes, pal = hcl.colors(5, "PuBu", rev = TRUE), main = "Wy", key.pos = NULL, reset = FALSE)
par(mfrow = c(1, 1))
cor(dep$acces_pied_min, dep$lag_acces)

acces <- dep %>% select(departement, acces_pied_min, lag_acces)
acces <- acces %>% mutate(bien_deservi=lag_acces>acces_pied_min)
acces <- acces %>% mutate(diff_ext_int=lag_acces-acces_pied_min)
view(acces)
#les 3 départements les mieux désservies par leurs voisins sont Matam, Bakel et Kanel. 
#Dans ces zones, aller se soigner dans les départements voisins font gagner
#en moyenne jusqu'a 50 minutes de marche. 