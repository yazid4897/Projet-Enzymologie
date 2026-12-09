"""Calcule 7 descripteurs Biopython depuis dataset_enzyme_substrat.pkl.

Sorties : descripteurs_enzymes.csv (une ligne par enzyme),
          dataset_7_descripteurs.pkl (liste [enzyme, substrat, liste_7, activite]),
          rapport_descripteurs.json.
Aucun calcul ou remplacement des activités (Q5N2G0 reste à None).
"""
from pathlib import Path
from collections import Counter
import csv
import json
import pickle
import math
from Bio.SeqUtils.ProtParam import ProteinAnalysis

BASE = Path(__file__).resolve().parent
AMINO_ACIDS = set('ACDEFGHIKLMNPQRSTVWY')
NAMES = [
    'longueur', 'masse_moleculaire_da', 'point_isoelectrique',
    'gravy', 'aromaticite', 'indice_instabilite', 'charge_nette_ph7'
]

def calculer_descripteurs(sequence):
    sequence = sequence.upper().strip()
    invalid = set(sequence) - AMINO_ACIDS
    if not sequence or invalid:
        raise ValueError(f'Séquence vide ou acides aminés non standards: {sorted(invalid)}')
    protein = ProteinAnalysis(sequence)
    values = [
        len(sequence),
        protein.molecular_weight(),
        protein.isoelectric_point(),
        protein.gravy(),
        protein.aromaticity(),
        protein.instability_index(),
        protein.charge_at_pH(7.0),
    ]
    if not all(math.isfinite(x) for x in values):
        raise ValueError('Descripteur non fini')
    return values


def main():
    with (BASE / 'dataset_enzyme_substrat.pkl').open('rb') as f:
        dataset = pickle.load(f)   # uniquement un fichier de confiance
    seq_by_enzyme = {}
    for enzyme, substrat, sequence, activite in dataset:
        if enzyme in seq_by_enzyme and seq_by_enzyme[enzyme] != sequence:
            raise ValueError(f'Séquences contradictoires pour {enzyme}')
        seq_by_enzyme[enzyme] = sequence
    descriptors = {enzyme: calculer_descripteurs(seq) for enzyme, seq in seq_by_enzyme.items()}
    with (BASE / 'descripteurs_enzymes.csv').open('w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f)
        writer.writerow(['enzyme', *NAMES])
        for enzyme, vals in sorted(descriptors.items()):
            writer.writerow([enzyme, *vals])
    enriched = [[enzyme, substrat, descriptors[enzyme], activite]
                for enzyme, substrat, sequence, activite in dataset]
    with (BASE / 'dataset_7_descripteurs.pkl').open('wb') as f:
        pickle.dump(enriched, f)
    target = [row for row in enriched if row[0] == 'Q5N2G0']
    assert len(target) == 18 and all(row[3] is None for row in target)
    assert sum(row[3] is None for row in enriched) == 18
    rapport = {'enzymes': len(descriptors), 'observations': len(enriched),
               'descripteurs_par_enzyme': len(NAMES),
               'noms_descripteurs': NAMES,
               'cible': 'Q5N2G0', 'lignes_cible_none': len(target),
               'controle_inclus': 'Sans Cetoacide',
               'note': 'Descripteurs calculés sur les séquences complètes; pas encore de descripteurs moléculaires.'}
    with (BASE / 'rapport_descripteurs.json').open('w', encoding='utf-8') as f:
        json.dump(rapport, f, ensure_ascii=False, indent=2)
    print(json.dumps(rapport, indent=2, ensure_ascii=False))
    print('Q5N2G0:', dict(zip(NAMES, descriptors['Q5N2G0'])))

if __name__ == '__main__':
    main()
