"""Construit dataset = [[enzyme, substrat, sequence, activite], ...].
Sources : onglet Tree_Sigma_Full du classeur fourni et FASTAs_TAMA (2).docx.
Le contrôle 'Sans Cetoacide' est inclus comme condition expérimentale.
"""
from pathlib import Path
import json
import pickle
import re
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter
from docx import Document

BASE = Path(__file__).resolve().parent
EXCEL = BASE / 'Dataset_Start&Go_UniversalAssay(1).xlsm'
FASTA_DOCX = BASE / 'FASTAs_TAMA (2).docx'
TARGET = 'Q5N2G0'
NS = {'m': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}


def read_sequences(path):
    sequences = {}
    current = None
    for paragraph in Document(path).paragraphs:
        line = paragraph.text.strip()
        if not line:
            continue
        if line.startswith('>'):
            match = re.match(r'^>[^|]+\|([^|]+)\|', line)
            current = match.group(1) if match else None
            if current:
                if current in sequences:
                    raise ValueError(f'Sequence FASTA dupliquee: {current}')
                sequences[current] = ''
        elif current:
            sequences[current] += re.sub(r'\s+', '', line)
    return sequences


def excel_column(cell_reference):
    letters = re.match(r'[A-Z]+', cell_reference).group()
    result = 0
    for ch in letters:
        result = 26 * result + ord(ch) - ord('A') + 1
    return result


def read_sheet(path):
    # Lecture non destructive des valeurs XLSM, macros conservees dans le fichier source.
    with zipfile.ZipFile(path) as archive:
        shared_xml = ET.fromstring(archive.read('xl/sharedStrings.xml'))
        shared = [''.join(t.text or '' for t in si.findall('.//m:t', NS))
                  for si in shared_xml.findall('m:si', NS)]
        xml = ET.fromstring(archive.read('xl/worksheets/sheet2.xml'))
        rows = {}
        for row in xml.findall('.//m:sheetData/m:row', NS):
            values = {}
            for cell in row.findall('m:c', NS):
                col = excel_column(cell.attrib['r'])
                val = cell.find('m:v', NS)
                inline = cell.find('m:is', NS)
                if val is not None:
                    value = shared[int(val.text)] if cell.get('t') == 's' else val.text
                elif inline is not None:
                    value = ''.join(t.text or '' for t in inline.findall('.//m:t', NS))
                else:
                    value = None
                values[col] = value
            rows[int(row.attrib['r'])] = values
    return rows


def build_dataset():
    sequences = read_sequences(FASTA_DOCX)
    rows = read_sheet(EXCEL)
    substrates = {i: rows[5][i] for i in range(14, 32)}  # N:AE, inclus
    dataset = []
    unmatched = set()
    enzyme_ids = set()
    for excel_row in sorted(rows):
        if excel_row < 9:
            continue
        row = rows[excel_row]
        enzyme = str(row.get(8) or '').strip()  # H = identifiant UniProt
        if not re.fullmatch(r'[A-Z0-9]{6,10}', enzyme) or enzyme == 'STOP':
            continue
        enzyme_ids.add(enzyme)
        sequence = sequences.get(enzyme)
        if sequence is None:
            unmatched.add(enzyme)
            continue  # Ne pas inventer de sequence
        for col, substrate in substrates.items():
            raw = row.get(col)
            if enzyme == TARGET:
                activity = None  # impose pour toutes les conditions
            elif raw is None or str(raw).strip() in ('', '???', 'None', '-', '---'):
                activity = None
            else:
                try:
                    activity = float(raw)
                except (ValueError, TypeError):
                    activity = None
            dataset.append([enzyme, substrate, sequence, activity])
    if TARGET not in sequences or TARGET not in enzyme_ids:
        raise ValueError('Enzyme cible introuvable dans les deux fichiers')
    if len([x for x in dataset if x[0] == TARGET]) != len(substrates):
        raise ValueError('Nombre inattendu de conditions pour la cible')
    assert all(x[3] is None for x in dataset if x[0] == TARGET)
    return dataset, {'enzymes_excel': len(enzyme_ids),
                     'enzymes_avec_sequence': len(enzyme_ids - unmatched),
                     'enzymes_sans_sequence': sorted(unmatched),
                     'sequences_fasta': len(sequences),
                     'substrats_et_controle': len(substrates),
                     'lignes_dataset': len(dataset),
                     'activites_numeriques': sum(isinstance(x[3], float) for x in dataset),
                     'activites_none': sum(x[3] is None for x in dataset),
                     'lignes_cible': sum(x[0] == TARGET for x in dataset)}


if __name__ == '__main__':
    dataset, rapport = build_dataset()
    with open(BASE / 'dataset_enzyme_substrat.pkl', 'wb') as f:
        pickle.dump(dataset, f)
    with open(BASE / 'dataset_enzyme_substrat.json', 'w', encoding='utf-8') as f:
        json.dump(dataset, f, ensure_ascii=False)
    with open(BASE / 'rapport_dataset.json', 'w', encoding='utf-8') as f:
        json.dump(rapport, f, indent=2, ensure_ascii=False)
    print(json.dumps(rapport, indent=2, ensure_ascii=False))
    print('Exemple cible :', [dataset[i][0:2] + ['<sequence>', dataset[i][3]] for i in range(len(dataset)) if dataset[i][0] == TARGET][:2])
