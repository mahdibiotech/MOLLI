[🇬🇧 English](README.md) · [🇫🇷 Français](README.fr.md)

# MOLLI — Intégration des données de liaison protéique et de transcriptomique

MOLLI est une application R/Shiny destinée à l’exploration interactive et à l’intégration de données de liaison de protéines régulatrices et de résultats d’expression différentielle en biologie hépatique.

> **Statut :** prototype de recherche en cours de développement. Un signal de liaison protéique associé à une expression différentielle est compatible avec une relation régulatrice potentielle, mais ne démontre pas à lui seul une régulation transcriptionnelle directe.

## Fonctionnalités

- **Sélection des gènes :** système partagé pour ajouter, retirer et explorer des gènes dans plusieurs vues.
- **Interactome :** heatmap de liaison binaire gène × protéine, similarité de Jaccard entre protéines, fréquences de liaison, combinaisons de protéines et réseau biparti gènes–protéines.
- **CRM / TSS :** affichage des régions régulatrices, coordonnées chromosomiques et TSS associés. Le jeu actuel contient une entrée régulatrice par gène ; il ne s’agit pas d’une annotation de promoteur au niveau transcript/isoforme.
- **Transcriptome :** Bubble Plot, heatmap du log2 fold-change signé, Volcano Plot, profils multi-études et principaux gènes différentiellement exprimés. Filtres par gène, comparaison StudiesCond, seuil FDR et significativité.
- **Fiche gène :** coordonnées CRM/TSS, protéines associées, nombre de protéines liées et profil RNA-seq.
- **Analyses intégratives :** enrichissement des gènes différentiellement exprimés parmi les gènes liés, test exact de Fisher, correction Benjamini–Hochberg, analyses séparées up/down, test de Wilcoxon entre gènes liés et non liés et réseau intégré.
- **Résumé technique :** dimensions des jeux, doublons, valeurs manquantes, recouvrement des données et fréquences de liaison.

Ces analyses sont exploratoires et doivent être interprétées selon le plan biologique de chaque expérience. Les contrôles de données sont techniques et ne constituent pas une analyse de qualité biologique.

## Fichiers d’entrée

L’application attend deux fichiers locaux :

1. Données de liaison régulatrice : `pool_MultiBind_ProseqActiveLiverPromoters_Annotated_withColnames.bed`, avec les colonnes `chrCRM`, `startCRM`, `endCRM`, `tssC`, `tssS`, `tssE`, `Name`, `inter`. Les colonnes supplémentaires représentent les protéines et leurs valeurs de liaison binaires.
2. Résultats RNA-seq : `RNAseq_DE_results.tsv`, avec les colonnes `gene`, `StudiesCond`, `abslogFC`, `FDR`, `State`. State indique up ou down ; le fold-change signé est reconstruit en interne.

Les jeux biologiques utilisés pendant le développement ne sont pas distribués dans ce dépôt et sont exclus via .gitignore. Placer les fichiers compatibles à côté de app.R ou adapter les chemins au début du script.

## Installation et lancement

R est requis ; RStudio est recommandé. Installer les packages :

```r
install.packages(c("shiny", "data.table", "dplyr", "pheatmap", "DT", "ggplot2", "colourpicker", "shinyWidgets", "scales"))
```

Puis :

```bash
git clone https://github.com/mahdibiotech/MOLLI.git
cd MOLLI
```

Dans R, lancer `shiny::runApp()` ou `shiny::runApp("app.R")`. Avec Rscript : `Rscript app.R`.

Les versions R et packages utilisées pendant le développement sont documentées dans MOLLI_sessionInfo.txt.

## Limites et évolutions

Les analyses sont principalement au niveau du gène ; les résultats dépendent de la structure et du nommage des fichiers ; les identifiants doivent être compatibles entre les deux jeux ; les fichiers sont chargés localement ; l’application reste monolithique ; les résultats intégratifs ne démontrent ni causalité ni régulation directe. Une validation sur d’autres jeux reste nécessaire.

Pistes : modularisation Shiny, import de sorties CRESCENT standardisées, traçabilité renforcée, analyses transcript/isoforme, vues DET/DTU/éléments transposables, nouveaux graphiques interactifs, exports, tests automatisés et déploiement Shiny.

## Contexte, attribution et licence

Ce dépôt contient le redéveloppement et l’extension d’une application préexistante. La base de données, le concept général et une partie du cadre de visualisation existaient avant les travaux présentés ici. Le travail a porté sur la restructuration, l’intégration transcriptomique, l’exploration interactive, les exports et les analyses intégratives.

Aucune licence open source n’est actuellement fournie. La réutilisation, la redistribution ou la modification ne doivent pas être considérées comme autorisées avant clarification des droits sur les composants préexistants.

## Auteur

**Mahdi Attabi** · Bioinformatique · [GitHub](https://github.com/mahdibiotech)

> Prototype de recherche destiné à l’analyse exploratoire ; ne pas utiliser seul pour une décision clinique ou médicale.