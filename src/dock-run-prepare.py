"""Prepare the fixed docking data from wwPDB PDB entries and the CCD.

Usage: python dock-run-prepare.py INPUT_DIRECTORY OUTPUT_MODULE
Input: AZM.cif, BZ1.cif, 1AZM.pdb, 3HS4.pdb, 4M2R.pdb
Coordinate references for evaluating poses are stored separately from
ligand-free receptor pockets and ideal isolated ligand conformers.
"""
from pathlib import Path
import hashlib
import json
import math
import shlex
import sys


def read_atoms(path):
    atoms = []
    for s in path.read_text().splitlines():
        if not s.startswith(('ATOM  ', 'HETATM')) or s[16] not in ' A':
            continue
        if s[76:78].strip() in ('H', 'D') or float(s[54:60]) <= 0:
            continue
        atoms.append(dict(record=s[:6].strip(), name=s[12:16].strip(),
                          residue=s[17:20].strip(), chain=s[21].strip(),
                          index=int(s[22:26]), element=s[76:78].strip().upper(),
                          xyz=[float(s[i:i+8]) for i in (30,38,46)]))
    return atoms


def coordinate_rows(atoms):
    return [[a['name'], a['element'], a['residue'], a['index'], a['chain'], *a['xyz']] for a in atoms]


def receptor(path, ccd):
    atoms = read_atoms(path)
    zinc = next(a for a in atoms if a['residue'] == 'ZN')
    nearby_protein = [a for a in atoms if a['record'] == 'ATOM' and a['chain'] == zinc['chain']
                      and math.dist(a['xyz'], zinc['xyz']) <= 21]
    donors = [a for a in nearby_protein if a['residue'] == 'HIS' and a['element'] == 'N'
              and math.dist(a['xyz'], zinc['xyz']) < 2.6]
    if len(donors) != 3:
        raise ValueError(f'{path} has {len(donors)} histidine donors')
    copies = set((a['chain'], a['index']) for a in atoms if a['residue'] == ccd)
    def ligand(key):
        return [a for a in atoms if (a['chain'],a['index']) == key and a['residue'] == ccd]
    active = ligand(min(copies, key=lambda key: min(math.dist(a['xyz'], zinc['xyz']) for a in ligand(key))))
    if min(math.dist(a['xyz'],zinc['xyz']) for a in active) > 2.6:
        raise ValueError('Expected a zinc-bound reference ligand')
    return (dict(atoms=coordinate_rows(nearby_protein),zinc=coordinate_rows([zinc])[0],
                 donors=coordinate_rows(donors),sha256=hashlib.sha256(path.read_bytes()).hexdigest()),
            dict(atoms=coordinate_rows(active),pdbId=path.stem,component=ccd))


def cif_loop(text, group):
    lines=text.splitlines()
    for start,line in enumerate(lines):
        if line.strip() != 'loop_':
            continue
        j=start+1
        headers=[]
        while j<len(lines) and lines[j].lstrip().startswith('_'):
            headers.append(lines[j].strip()); j+=1
        if not headers or not headers[0].startswith(group + '.'):
            continue
        names=[key.split('.',1)[1] for key in headers]
        tokens=[]
        while j<len(lines) and not lines[j].lstrip().startswith('#') and lines[j].strip()!='loop_':
            tokens.extend(shlex.split(lines[j],comments=False)); j+=1
        if len(tokens)%len(names):
            raise ValueError('Unexpected CCD loop length')
        return [dict(zip(names,tokens[i:i+len(names)])) for i in range(0,len(tokens),len(names))]
    raise ValueError('Missing CCD loop '+group)


def ideal_ligand(path):
    data=path.read_text('utf8')
    rows=cif_loop(data,'_chem_comp_atom')
    heavy=[a for a in rows if a['type_symbol'] not in ('H','D')]
    identifiers=[a['atom_id'] for a in heavy]
    bonds=[]
    for b in cif_loop(data,'_chem_comp_bond'):
        a,c=b['atom_id_1'],b['atom_id_2']
        if a in identifiers and c in identifiers:
            bonds.append([identifiers.index(a),identifiers.index(c)])
    return dict(atoms=[[a['atom_id'],a['type_symbol'],*[float(a['pdbx_model_Cartn_'+c+'_ideal']) for c in 'xyz']] for a in heavy],
                bonds=bonds,sha256=hashlib.sha256(path.read_bytes()).hexdigest())


if __name__ == '__main__':
    root=Path(sys.argv[1])
    receptors,benchmarks={},{}
    for pdb,ccd in [('1AZM','AZM'),('3HS4','AZM'),('4M2R','BZ1')]:
        model,benchmark=receptor(root/(pdb+'.pdb'),ccd)
        # The separate 4M2R structure is a secondary benchmark only.
        key={'1AZM':'CA1','3HS4':'CA2','4M2R':'4M2R'}[pdb]
        receptors[key]=model
        benchmarks[pdb]=benchmark
    ligands={ccd:ideal_ligand(root/(ccd+'.cif')) for ccd in ['AZM','BZ1']}
    output='// wwPDB CC0 · built from the archive files named in dock-run-prepare.py.\n'
    for name,data in [('receptorData',receptors),('ligandData',ligands),('evaluationData',benchmarks)]:
        output+='export const '+name+' = '+json.dumps(data,separators=(',',':'))+';\n'
    Path(sys.argv[2]).write_text(output,encoding='utf8')
