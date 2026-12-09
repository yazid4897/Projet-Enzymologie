from Structuration_data_set import *

#prompt 1
# Exemple d'utilisation
if __name__ == "__main__":
    accession_recherchee = "P44336"

    resultats = enzymes_meme_classe(accession_recherchee)

    print("Accessions de la même famille :")
    print(resultats)
    print("Nombre d'autres enzymes :", len(resultats))


    #prompt 2 

    # 1. Récupérer les enzymes de la même famille
    accessions = enzymes_meme_classe(accession_recherchee)

    # 2. Calculer la moyenne des descripteurs
    moyennes = moyenne_descripteurs(accessions)

    # 3. Afficher les moyennes des colonnes N et suivantes
    print(moyennes[13:])

    # 4. Accéder à la moyenne d'une colonne précise
    # Exemple : colonne N = indice 13
    print("Moyenne de la colonne N :", moyennes[13])