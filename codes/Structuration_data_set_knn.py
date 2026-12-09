
import re
import openpyxl
from Bio import Phylo
from io import StringIO

FICHIER = "C:\\Users\\HP\\Desktop\\Work\\Visual Studio\\Enzymologie_startngo\\TD_Datasets\\Dataset_Start&Go_UniversalAssay.xlsm"
ONGLET = "Tree"


def charger_arbre(fichier=FICHIER, onglet=ONGLET):
    """Charge l'arbre Newick depuis l'onglet Excel."""
    wb = openpyxl.load_workbook(
        fichier, read_only=True, data_only=True
    )
    ws = wb[onglet]

    newick = next(
        (cell for row in ws.iter_rows(values_only=True)
         for cell in row
         if isinstance(cell, str) and cell.strip().startswith("(")),
        None
    )
    wb.close()

    if newick is None:
        raise ValueError("Aucun arbre Newick trouvé.")

    return Phylo.read(StringIO(newick), "newick")


def extraire_infos(nom):
    """
    Extrait l'accession et le nom de famille du label.
    Exemple : sp|P44336|SERC_HAEIN
    """
    parties = nom.split("|")

    if len(parties) < 3:
        return None, None

    accession = parties[1]
    annotation = parties[2]

    # Le nom de famille est la partie avant "_"
    famille = annotation.split("_")[0]

    # Les labels contenant une accession à la place
    # d'une annotation ne permettent pas d'identifier
    # la famille de manière fiable.
    if famille == accession or famille == "Release":
        famille = None

    return accession, famille


def enzymes_meme_classe(accession, arbre=None):
    """
    Retourne les accessions de la même famille
    que l'accession recherchée.
    """
    if arbre is None:
        arbre = charger_arbre()

    informations = {
        acc: famille
        for feuille in arbre.get_terminals()
        for acc, famille in [extraire_infos(feuille.name)]
        if acc is not None
    }

    accession = accession.strip()

    if accession not in informations:
        raise ValueError(
            f"Accession absente de l'arbre : {accession}"
        )

    famille_cible = informations[accession]

    if famille_cible is None:
        raise ValueError(
            f"La famille de {accession} n'est pas "
            "explicitement identifiable dans le label "
            "de l'arbre. Une classification par clades "
            "phylogénétiques sera nécessaire."
        )

    return sorted([
        acc for acc, famille in informations.items()
        if famille == famille_cible and acc != accession
    ])






## 2ème prompt : 

import openpyxl
from collections import defaultdict
from numbers import Real


def moyenne_descripteurs(
    accessions,
    fichier=FICHIER,
    onglet="Tree_Sigma_Full",
    ligne_entetes=16,
    ligne_debut=18,
    colonne_accession=8,
    premiere_colonne_descripteurs=14
):
    """
    Calcule la moyenne de chaque colonne numérique pour
    les enzymes dont l'accession figure dans accessions.

    Retourne une liste alignée sur les colonnes Excel :
    indice 0 = colonne A, indice 13 = colonne N, etc.

    Les colonnes avant premiere_colonne_descripteurs
    sont laissées à None.
    """

    if not accessions:
        raise ValueError("La liste d'accessions est vide.")

    accessions = set(accessions)

    wb = openpyxl.load_workbook(
        fichier, read_only=True, data_only=True
    )
    ws = wb[onglet]

    nb_colonnes = ws.max_column
    resultats = [None] * nb_colonnes
    sommes = defaultdict(float)
    effectifs = defaultdict(int)
    trouvees = set()

    try:
        for row in ws.iter_rows(
            min_row=ligne_debut,
            max_col=nb_colonnes,
            values_only=True
        ):
            accession = row[colonne_accession - 1]

            if accession not in accessions:
                continue

            trouvees.add(accession)

            # Calcul des moyennes des colonnes de descripteurs
            for col in range(
                premiere_colonne_descripteurs - 1,
                nb_colonnes
            ):
                valeur = row[col]

                if isinstance(valeur, Real) and not isinstance(
                    valeur, bool
                ):
                    sommes[col] += valeur
                    effectifs[col] += 1

        if not trouvees:
            raise ValueError(
                "Aucune accession de la liste n'a été trouvée "
                "dans l'onglet Tree_Sigma_Full."
            )

        for col, somme in sommes.items():
            resultats[col] = somme / effectifs[col]

        manquantes = accessions - trouvees
        if manquantes:
            print(
                "Attention, accessions absentes du tableau :",
                sorted(manquantes)
            )

        return resultats

    finally:
        wb.close()
