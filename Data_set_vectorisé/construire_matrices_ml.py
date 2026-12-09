"""Construire les matrices ML avec split 60/40 par enzyme.

Entrée : dataset_7_descripteurs.pkl (liste [enzyme, substrat, sept_descripteurs, activite]).
Sorties : matrices_ml_60_40.npz, matrices_ml_60_40.csv, rapport_matrices_ml.json.
Le contrôle 'Sans Cetoacide' est exclu. Q5N2G0 est gardée uniquement pour la prédiction.
"""
from pathlib import Path
import csv
import json
import pickle
import numpy as np
from sklearn.model_selection import GroupShuffleSplit
from sklearn.preprocessing import OneHotEncoder

BASE = Path(__file__).resolve().parent
TARGET = 'Q5N2G0'
CONTROL = 'Sans Cetoacide'
SEED = 42
FEATURES_ENZYME = ['longueur', 'masse_moleculaire_da', 'point_isoelectrique',
                   'gravy', 'aromaticite', 'indice_instabilite', 'charge_nette_ph7']


def main():
    with (BASE / 'dataset_7_descripteurs.pkl').open('rb') as f:
        rows = pickle.load(f)  # uniquement charger des fichiers de confiance
    target_rows = [row for row in rows if row[0] == TARGET and row[1] != CONTROL]
    known_rows = [row for row in rows if row[0] != TARGET and row[1] != CONTROL and row[3] is not None]
    if not target_rows or not known_rows or any(row[3] is not None for row in target_rows):
        raise ValueError('Jeu de données cible ou entrainement inattendu.')

    # One-hot uniquement sur les substrats connus de l'apprentissage ; pas d'apprentissage sur l'enzyme cible.
    categories = sorted({row[1] for row in known_rows})
    encoder = OneHotEncoder(categories=[categories], handle_unknown='error', sparse_output=False)
    subs_known = np.array([[r[1]] for r in known_rows], dtype=object)
    subs_target = np.array([[r[1]] for r in target_rows], dtype=object)
    one_hot_known = encoder.fit_transform(subs_known)
    one_hot_target = encoder.transform(subs_target)

    enzyme_known = np.asarray([r[2] for r in known_rows], dtype=float)
    enzyme_target = np.asarray([r[2] for r in target_rows], dtype=float)
    X = np.hstack([enzyme_known, one_hot_known])
    y = np.asarray([float(r[3]) for r in known_rows])
    groups = np.asarray([r[0] for r in known_rows], dtype=str)
    substrates = np.asarray([r[1] for r in known_rows], dtype=str)
    X_pred = np.hstack([enzyme_target, one_hot_target])
    prediction_substrates = np.asarray([r[1] for r in target_rows], dtype=str)

    splitter = GroupShuffleSplit(n_splits=1, train_size=0.60, test_size=0.40, random_state=SEED)
    train_ids, test_ids = next(splitter.split(X, y, groups=groups))
    assert not set(groups[train_ids]) & set(groups[test_ids])
    assert TARGET not in groups
    names = FEATURES_ENZYME + ['substrat__' + s for s in categories]
    assert X.shape[1] == 24 and X_pred.shape[1] == 24
    assert np.isfinite(X).all() and np.isfinite(y).all() and np.isfinite(X_pred).all()
    np.savez_compressed(BASE / 'matrices_ml_60_40.npz',
                        X_train=X[train_ids], X_test=X[test_ids],
                        y_train=y[train_ids], y_test=y[test_ids],
                        X_prediction=X_pred,
                        enzyme_train=groups[train_ids], enzyme_test=groups[test_ids],
                        substrat_train=substrates[train_ids], substrat_test=substrates[test_ids],
                        substrat_prediction=prediction_substrates,
                        noms_variables=np.asarray(names, dtype=str))
    with (BASE / 'matrices_ml_60_40.csv').open('w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['partition', 'enzyme', 'substrat', *names, 'activite'])
        for part, indexes in [('train', train_ids), ('test', test_ids)]:
            for j in indexes:
                w.writerow([part, groups[j], substrates[j], *X[j].tolist(), y[j]])
        for r, features in zip(target_rows, X_pred):
            w.writerow(['prediction', TARGET, r[1], *features.tolist(), ''])
    report = {
        'ratio_demande': '60/40', 'split': 'par enzyme (GroupShuffleSplit)', 'random_state': SEED,
        'nombre_variables': len(names), 'variables_enzymatiques': len(FEATURES_ENZYME),
        'variables_one_hot_substrats': len(categories), 'nombre_lignes_train': len(train_ids),
        'nombre_lignes_test': len(test_ids), 'nombre_enzymes_train': len(set(groups[train_ids])),
        'nombre_enzymes_test': len(set(groups[test_ids])),
        'ratio_train_observations': round(len(train_ids) / len(X), 6),
        'nombre_lignes_cible': len(target_rows), 'nombre_enzymes_cible': 1,
        'controle_exclu': CONTROL,
        'aucune_enzyme_commune_train_test': not bool(set(groups[train_ids]) & set(groups[test_ids])),
        'cible_absente_train_test': TARGET not in set(groups),
        'scaling': 'non applique (a ajuster uniquement sur X_train si necessaire)',
        'noms_variables': names}
    (BASE / 'rapport_matrices_ml.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k != 'noms_variables'}, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
