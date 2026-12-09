# Prédiction d'activités enzymatiques par machine learning

**Langage :** Python
**Bibliothèques :** scikit-learn, NumPy, Matplotlib, Biopython

## Objectif

Ce projet prédit les activités inconnues de l'enzyme **Q5G2N0** à partir d'un jeu de données au format CSV.

Le jeu de données initial contient les mesures expérimentales des activités de 452 enzymes avec 7 substrats différents. Il contient aussi leurs propriétés physico-chimiques.

## Démarche

L'idée était de trouver des corrélations entre la séquence peptidique de Q5G2N0, qui renseigne sur la fonction de l'enzyme, et les séquences des enzymes du jeu de données. Le module Biopython permet de calculer les propriétés d'une enzyme à partir de sa séquence peptidique.

La principale difficulté a été le choix des descripteurs pertinents à fournir en entrée du modèle. Il a fallu se familiariser avec les notions de base en enzymologie.

## Modèles et évaluation

- **Répartition des données :** 60 % pour l'entraînement et 40 % pour le test des performances.
- **Modèles testés (scikit-learn et XGBoost) :** Random Forest, Extra Trees, Gradient Boosting, XGBoost.
- **Évaluation :** les modèles ont reçu les mêmes descripteurs en entrée. Leurs hyperparamètres ont ensuite été optimisés. Les performances ont été évaluées principalement par validation croisée, avec la MSE et le score R².

## Résultats

Le meilleur score R² après validation croisée est d'environ 0,3, obtenu avec Extra Trees.

## Enseignements

Ce projet m'a appris l'importance de la taille et du contenu du jeu de données. Une grande majorité des données correspondait à du bruit expérimental, c'est-à-dire à des activités mesurées très faibles. Ce bruit a biaisé les modèles : ils semblaient mieux performer sur les enzymes peu actives que sur les cas extrêmes, où les activités sont élevées.

Comprendre ce déséquilibre m'a conduit à transformer le problème de régression en deux sous-problèmes :

1. **Classification :** déterminer si l'activité de l'enzyme a plus de chances d'être faible ou élevée.
2. **Régression :** prédire les activités avec les modèles les plus adaptés.

## Usage de l'IA dans le projet

- Structuration du jeu de données
- Conseils sur le choix des descripteurs
- Mise en forme du fichier README
