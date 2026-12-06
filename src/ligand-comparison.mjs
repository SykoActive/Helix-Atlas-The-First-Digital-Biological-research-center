import { poseReference } from "./poses.mjs";


function decode(table) {
  return table.split("\n").map(row => {
    const [name, element, code, number, x, y, z] = row.split(" ");
    return {name, element, residue: code + " " + number, x: Number(x), y: Number(y), z: Number(z)};
  });
}

const distance = (a,b) => Math.hypot(a.x-b.x, a.y-b.y, a.z-b.z);
const round = number => Number(number.toFixed(4));

function measure(id, compound, ligand, pocket, resolutionAngstrom, cutoff) {
  const zinc = pocket.find(a => a.element === "ZN");
  const nitrogenDistances = ligand.filter(a=>a.element==="N").map(a=>({name:a.name,distance:distance(a,zinc)}));
  nitrogenDistances.sort((a,b) => a.distance-b.distance);
  const residues = new Map();
  let contactPairs = 0;
  let closestContact = Infinity;
  for (const proteinAtom of pocket) {
    if (proteinAtom === zinc) continue;
    for (const ligandAtom of ligand) {
      const d = distance(proteinAtom, ligandAtom);
      closestContact = Math.min(closestContact,d);
      if (d > cutoff) continue;
      contactPairs++;
      const residue = proteinAtom.residue;
      const entry = residues.get(residue) || {residue, pairs:0, closest:Infinity};
      entry.pairs++;
      entry.closest = Math.min(entry.closest,d);
      residues.set(residue,entry);
    }
  }
  const contacts = [...residues.values()].map(r=>({...r,closest:round(r.closest)}));
  contacts.sort((a,b)=>a.closest-b.closest);
  return {pdbId:id, compound, source:"https://www.rcsb.org/structure/"+id, chain:"A",
    ligandResidue:ligand[0].residue, resolutionAngstrom, ligandHeavyAtoms:ligand.length,
    zincDistance:round(nitrogenDistances[0].distance), zincDonor:nitrogenDistances[0].name,
    contacts, contactPairs, contactingResidues:contacts.length, closestContact:round(closestContact)};
}

export function compareLigands({cutoff=4}={}) {
  if (!Number.isFinite(cutoff) || cutoff < 3 || cutoff > 5) throw new RangeError("Choose a contact cutoff from 3 to 5 Å.");
  const ref=poseReference();
  const compounds=[
    measure("3HS4","Acetazolamide",ref.ligand,ref.pocket,1.10,cutoff),
    measure("4M2R","Brinzolamide",decode(bz1Ligand),decode(bz1Pocket),1.99,cutoff),
  ];
  const sharedResidues=compounds[0].contacts.filter(r=>compounds[1].contacts.some(other=>other.residue===r.residue)).map(r=>r.residue);
  return {target:"Human carbonic anhydrase II", evidence:"Deposited X-ray structures",
    cutoff, units:"Å", compounds, sharedResidues,
    method:"Contacts count protein–ligand heavy-atom pairs within the cutoff. Hydrogen atoms, solvent, additives and alternate locations other than blank or A are excluded. The closest ligand nitrogen to zinc is measured separately. Residue numbers use the author numbering in chain A of each deposition.",
    interpretation:"These geometries reflect two crystal experiments. Ligand size and the choice of distance cutoff affect raw contact counts. Neither a distance nor a count measures binding affinity."};
}

// PDB 4M2R chain A, author residue 302 and the protein/metal heavy atoms
// within 5 Å of it. Blank or primary (A) alternate locations only.
const bz1Ligand = `C3 C BZ1 302 19.332 7.793 13.905
C9 C BZ1 302 17.076 3.369 14.487
C10 C BZ1 302 16.034 4.213 14.756
C11 C BZ1 302 18.301 3.516 13.645
C12 C BZ1 302 18.611 4.965 13.482
S1 S BZ1 302 15.348 0.685 16.854
C4 C BZ1 302 19.83 9.133 13.476
C5 C BZ1 302 19.803 1.932 10.529
C6 C BZ1 302 19.576 2.747 11.777
S2 S BZ1 302 14.996 3.467 15.786
N2 N BZ1 302 15.947 -0.685 16.208
O3 O BZ1 302 13.89 0.785 16.853
O4 O BZ1 302 15.825 0.875 18.229
C7 C BZ1 302 15.88 2.025 15.872
C8 C BZ1 302 17.058 2.107 15.091
S3 S BZ1 302 16.08 5.806 14.071
O2 O BZ1 302 15.847 6.569 15.288
O5 O BZ1 302 15.024 5.99 13.076
N3 N BZ1 302 17.614 5.999 13.468
N1 N BZ1 302 18.277 2.776 12.407
C2 C BZ1 302 18.185 7.254 13.12
O1 O BZ1 302 20.032 10.149 14.389
C1 C BZ1 302 21.189 10.172 15.15`;
const bz1Pocket = `CZ2 C TRP 5 23.536 0.605 11.547
CH2 C TRP 5 22.924 -0.603 11.764
CG C ASN 62 18.314 1.23 6.466
OD1 O ASN 62 18.558 0.008 6.581
ND2 N ASN 62 17.666 1.911 7.401
CB C HIS 64 20.733 -1.798 8.822
CG C HIS 64 22.021 -1.059 8.628
CD2 C HIS 64 22.267 0.232 8.304
NE2 N HIS 64 23.632 0.376 8.221
CG C GLN 92 11.506 5.144 10.995
CD C GLN 92 12.252 3.816 11.207
NE2 N GLN 92 13.505 3.914 11.545
ND1 N HIS 94 12.878 0.515 12.244
CD2 C HIS 94 13.602 -1.53 12.527
CE1 C HIS 94 13.386 0.449 13.46
NE2 N HIS 94 13.837 -0.779 13.657
ND1 N HIS 96 16.58 -5.091 14.002
CD2 C HIS 96 14.547 -4.656 14.683
CE1 C HIS 96 16.54 -3.815 14.331
NE2 N HIS 96 15.316 -3.523 14.733
OE1 O GLU 106 16.157 -4.376 17.68
CB C HIS 119 11.042 -1.236 15.694
CG C HIS 119 11.727 -2.188 16.607
ND1 N HIS 119 13.091 -2.412 16.574
CD2 C HIS 119 11.231 -2.999 17.573
CE1 C HIS 119 13.403 -3.303 17.5
NE2 N HIS 119 12.295 -3.667 18.122
CB C VAL 121 10.703 4.721 15.031
CG1 C VAL 121 11.624 5.735 15.752
CG2 C VAL 121 11.377 3.367 14.862
CD1 C PHE 131 13.328 10.743 14.891
CD2 C PHE 131 15.253 11.408 13.707
CE1 C PHE 131 13.866 9.501 15.102
CE2 C PHE 131 15.8 10.18 13.923
CZ C PHE 131 15.107 9.228 14.613
CB C VAL 135 17.94 10.972 18.524
CG1 C VAL 135 16.901 10.371 17.584
CG2 C VAL 135 18.78 12.025 17.824
CD1 C LEU 141 14.17 7.264 18.684
CB C VAL 143 10.627 2.041 19.763
CG1 C VAL 143 10.465 1.122 18.592
CG2 C VAL 143 11.664 3.12 19.434
C C SER 197 17.722 2.321 22.259
O O SER 197 16.969 1.359 22.105
N N LEU 198 18.23 3.013 21.247
CA C LEU 198 18.24 2.497 19.883
C C LEU 198 18.947 1.149 19.882
O O LEU 198 19.904 0.953 20.637
CB C LEU 198 18.988 3.434 18.95
CG C LEU 198 18.586 4.891 18.856
CD1 C LEU 198 19.533 5.559 17.859
CD2 C LEU 198 17.1 5.008 18.454
N N THR 199 18.518 0.215 19.029
CA C THR 199 19.216 -1.066 19.012
C C THR 199 20.267 -1.162 17.907
CB C THR 199 18.264 -2.254 18.922
OG1 O THR 199 17.521 -2.179 17.707
CG2 C THR 199 17.311 -2.287 20.122
N N THR 200 20.434 -0.077 17.154
CA C THR 200 21.464 0.035 16.137
CB C THR 200 20.838 0.192 14.739
OG1 O THR 200 19.981 1.337 14.749
CG2 C THR 200 20.028 -1.014 14.39
O O PRO 201 22.721 3.425 14.591
CG C PRO 202 23.198 7.092 16.587
CD C PRO 202 22.814 5.974 15.641
CD1 C LEU 204 21.46 9.469 19.163
CE2 C TRP 209 13.59 -0.122 22.258
CZ2 C TRP 209 13.903 -0.423 20.941
CZ3 C TRP 209 11.676 -1.372 20.741
CH2 C TRP 209 12.939 -1.043 20.196
ZN ZN ZN 301 14.485 -1.723 15.316`;

