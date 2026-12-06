// CC0 archive data from PDB 3HS4, deposited coordinates and connectivity.
const ligandTable = `2095 C1 C AZM 701 -5.095 2.081 15.8
2096 C2 C AZM 701 -4.692 3.959 14.342
2097 C3 C AZM 701 -5.842 5.662 13.147
2098 C4 C AZM 701 -5.697 6.765 12.12
2099 N1 N AZM 701 -5.424 -0.555 16.188
2100 N2 N AZM 701 -3.597 3.326 14.709
2101 N3 N AZM 701 -3.82 2.185 15.542
2102 N4 N AZM 701 -4.685 5.076 13.508
2103 O1 O AZM 701 -5.327 1.056 18.082
2104 O2 O AZM 701 -7.246 1.049 16.567
2105 O3 O AZM 701 -6.936 5.292 13.55
2106 S1 S AZM 701 -5.854 0.821 16.793
2107 S2 S AZM 701 -6.073 3.304 15.033`;
const pocketTable = `19 NE1 N TRP 5 4.472 1.841 11.609
20 CE2 C TRP 5 3.635 0.742 11.767
22 CZ2 C TRP 5 2.244 0.638 11.648
23 CZ3 C TRP 5 2.48 -1.677 12.19
24 CH2 C TRP 5 1.699 -0.602 11.865
37 CE1 C TYR 7 0.611 -5.006 11.499
38 CE2 C TYR 7 0.747 -5.994 13.66
39 CZ C TYR 7 0.251 -5.013 12.826
40 OH O TYR 7 -0.6 -4.03 13.272
114 CZ3 C TRP 16 2.808 -3.094 17.332
115 CH2 C TRP 16 2.575 -3.696 16.097
220 N N SER 29 -1.793 -1.375 24.784
221 CA C SER 29 -2.842 -2.235 24.28
222 C C SER 29 -2.319 -3.138 23.191
223 O O SER 29 -1.344 -2.749 22.51
224 CB C SER 29 -3.985 -1.388 23.75
225 OG O SER 29 -4.613 -0.674 24.795
226 N N PRO 30 -2.954 -4.241 22.921
227 CA C PRO 30 -4.11 -4.803 23.607
230 CB C PRO 30 -4.635 -5.801 22.57
231 CG C PRO 30 -3.343 -6.362 22.004
232 CD C PRO 30 -2.469 -5.157 21.841
483 CB C ASN 62 -2.639 1.953 5.283
484 CG C ASN 62 -2.923 1.092 6.473
485 OD1 O ASN 62 -2.638 -0.089 6.524
486 ND2 N ASN 62 -3.431 1.687 7.519
495 CB C HIS 64 -0.589 -1.841 8.721
496 CG C HIS 64 0.683 -1.091 8.572
498 CD2 C HIS 64 0.931 0.22 8.371
505 CB C ALA 65 -5.268 -3.056 8.677
518 CA C ASN 67 -9.238 1.315 6.61
521 CB C ASN 67 -8.482 2.578 6.961
522 CG C ASN 67 -7.333 2.397 7.886
523 OD1 O ASN 67 -7.284 1.375 8.566
524 ND2 N ASN 67 -6.442 3.345 7.915
528 O O VAL 68 -13.07 3.733 7.744
537 CG C GLU 69 -10.375 6.232 5.387
538 CD C GLU 69 -9.54 6.731 4.238
540 OE2 O GLU 69 -8.316 6.454 4.301
567 OD2 O ASP 72 -11.971 12.754 11.434
696 C C LEU 90 -15.149 8.606 12.843
702 N N ILE 91 -13.908 8.201 12.794
703 CA C ILE 91 -13.004 8.541 11.704
704 C C ILE 91 -12.777 7.383 10.751
705 O O ILE 91 -12.71 7.591 9.543
706 CB C ILE 91 -11.671 9.124 12.208
707 CG1 C ILE 91 -10.743 9.519 11.049
708 CG2 C ILE 91 -10.941 8.271 13.247
709 CD1 C ILE 91 -9.528 10.302 11.516
710 N N GLN 92 -12.648 6.16 11.247
711 CA C GLN 92 -12.356 5.022 10.414
712 C C GLN 92 -12.645 3.759 11.168
713 O O GLN 92 -12.683 3.767 12.387
714 CB C GLN 92 -10.925 5.035 9.899
715 CG C GLN 92 -9.893 5.046 10.993
716 CD C GLN 92 -9.099 3.817 11.085
717 OE1 O GLN 92 -9.618 2.747 11.268
718 NE2 N GLN 92 -7.841 3.905 10.933
719 N N PHE 93 -12.782 2.662 10.443
720 CA C PHE 93 -12.666 1.362 11.037
721 C C PHE 93 -11.68 0.514 10.239
722 O O PHE 93 -11.458 0.728 9.049
723 CB C PHE 93 -13.995 0.637 11.261
730 N N HIS 94 -11.163 -0.501 10.908
731 CA C HIS 94 -10.28 -1.459 10.318
732 C C HIS 94 -10.336 -2.74 11.126
733 O O HIS 94 -10.975 -2.76 12.178
734 CB C HIS 94 -8.829 -0.958 10.248
735 CG C HIS 94 -8.287 -0.691 11.607
736 ND1 N HIS 94 -8.477 0.5 12.272
737 CD2 C HIS 94 -7.664 -1.5 12.461
738 CE1 C HIS 94 -7.946 0.393 13.481
739 NE2 N HIS 94 -7.451 -0.821 13.649
740 N N PHE 95 -9.665 -3.768 10.665
741 CA C PHE 95 -9.594 -5.061 11.313
742 C C PHE 95 -8.162 -5.479 11.495
743 O O PHE 95 -7.243 -5.017 10.831
751 N N HIS 96 -7.998 -6.45 12.391
752 CA C HIS 96 -6.811 -7.251 12.547
755 CB C HIS 96 -6.144 -7.039 13.912
756 CG C HIS 96 -5.863 -5.596 14.17
757 ND1 N HIS 96 -4.639 -5.029 13.985
758 CD2 C HIS 96 -6.665 -4.581 14.607
759 CE1 C HIS 96 -4.712 -3.738 14.302
760 NE2 N HIS 96 -5.944 -3.406 14.67
824 N N GLU 106 -6.557 -8.957 18.677
825 CA C GLU 106 -5.537 -8.27 19.476
828 CB C GLU 106 -5.484 -6.809 19.076
829 CG C GLU 106 -5.058 -6.665 17.654
830 CD C GLU 106 -4.334 -5.407 17.375
831 OE1 O GLU 106 -4.943 -4.349 17.619
832 OE2 O GLU 106 -3.175 -5.446 16.898
839 ND1 N HIS 107 -8.494 -5.26 22.229
841 CE1 C HIS 107 -8.094 -4.1 22.692
842 NE2 N HIS 107 -7.792 -4.152 23.981
921 C C GLU 117 -11.262 -6.721 14.841
922 O O GLU 117 -10.35 -6.313 14.093
923 CB C GLU 117 -10.105 -7.72 16.809
924 CG C GLU 117 -10.567 -6.782 17.886
925 CD C GLU 117 -9.658 -6.725 19.078
926 OE1 O GLU 117 -8.976 -7.738 19.395
927 OE2 O GLU 117 -9.602 -5.644 19.733
929 CA C LEU 118 -12.823 -4.906 14.32
930 C C LEU 118 -12.6 -3.758 15.288
931 O O LEU 118 -13.008 -3.837 16.453
936 N N HIS 119 -11.979 -2.708 14.831
937 CA C HIS 119 -11.744 -1.49 15.573
938 C C HIS 119 -12.418 -0.321 14.894
939 O O HIS 119 -12.053 0.055 13.77
940 CB C HIS 119 -10.224 -1.199 15.65
941 CG C HIS 119 -9.52 -2.175 16.553
942 ND1 N HIS 119 -8.181 -2.362 16.497
943 CD2 C HIS 119 -10.058 -3.004 17.481
944 CE1 C HIS 119 -7.891 -3.281 17.4
945 NE2 N HIS 119 -9.005 -3.673 18.024
946 N N LEU 120 -13.423 0.25 15.549
947 CA C LEU 120 -14.077 1.489 15.131
948 C C LEU 120 -13.446 2.623 15.925
949 O O LEU 120 -13.578 2.682 17.146
950 CB C LEU 120 -15.573 1.401 15.332
954 N N VAL 121 -12.725 3.482 15.225
955 CA C VAL 121 -11.889 4.482 15.854
956 C C VAL 121 -12.588 5.833 15.879
957 O O VAL 121 -13.049 6.296 14.84
958 CB C VAL 121 -10.553 4.605 15.088
959 CG1 C VAL 121 -9.648 5.623 15.732
960 CG2 C VAL 121 -9.852 3.27 14.949
961 N N HIS 122 -12.652 6.441 17.058
962 CA C HIS 122 -13.304 7.705 17.267
963 C C HIS 122 -12.42 8.682 17.995
964 O O HIS 122 -11.637 8.249 18.834
971 N N TRP 123 -12.54 9.963 17.735
972 CA C TRP 123 -11.73 10.955 18.409
975 CB C TRP 123 -10.721 11.612 17.463
976 CG C TRP 123 -11.289 12.26 16.256
977 CD1 C TRP 123 -11.528 11.68 15.078
979 NE1 N TRP 123 -12.043 12.565 14.211
1033 N N PHE 131 -8.078 14.685 14.769
1034 CA C PHE 131 -7.49 13.448 15.214
1035 C C PHE 131 -6.053 13.61 15.651
1036 O O PHE 131 -5.622 13.007 16.641
1037 CB C PHE 131 -7.627 12.45 14.058
1038 CG C PHE 131 -7.071 11.11 14.376
1039 CD1 C PHE 131 -7.83 10.141 14.986
1040 CD2 C PHE 131 -5.75 10.762 14.075
1041 CE1 C PHE 131 -7.336 8.912 15.296
1042 CE2 C PHE 131 -5.241 9.526 14.393
1043 CZ C PHE 131 -6.033 8.577 14.991
1044 N N GLY 132 -5.235 14.368 14.893
1045 CA C GLY 132 -3.849 14.538 15.249
1068 CA C VAL 135 -3.858 11.341 19.812
1071 CB C VAL 135 -3.205 10.64 18.599
1072 CG1 C VAL 135 -4.26 9.988 17.734
1073 CG2 C VAL 135 -2.296 11.549 17.829
1112 CA C LEU 141 -9.627 8.461 21.293
1115 CB C LEU 141 -8.612 7.59 20.546
1116 CG C LEU 141 -7.743 8.284 19.519
1117 CD1 C LEU 141 -7.048 7.182 18.659
1118 CD2 C LEU 141 -8.266 9.357 18.81
1119 N N ALA 142 -11.496 6.993 21.414
1120 CA C ALA 142 -12.306 5.892 21.919
1121 C C ALA 142 -12.36 4.889 20.796
1122 O O ALA 142 -12.773 5.227 19.69
1124 N N VAL 143 -11.883 3.683 21.049
1125 CA C VAL 143 -11.908 2.622 20.05
1126 C C VAL 143 -12.871 1.552 20.541
1127 O O VAL 143 -12.721 1.044 21.635
1128 CB C VAL 143 -10.527 2.08 19.692
1129 CG1 C VAL 143 -10.678 1.03 18.577
1130 CG2 C VAL 143 -9.57 3.167 19.272
1131 N N LEU 144 -13.863 1.289 19.713
1132 CA C LEU 144 -14.819 0.249 19.924
1133 C C LEU 144 -14.295 -1.007 19.236
1134 O O LEU 144 -14.13 -1.027 18.038
1139 N N GLY 145 -14.012 -2.034 20.037
1140 CA C GLY 145 -13.471 -3.289 19.562
1537 OH O TYR 194 -6.473 -2.575 25.564
1546 CA C GLY 196 -4.868 1.906 26.732
1547 C C GLY 196 -4.283 2.818 25.683
1548 O O GLY 196 -4.191 4.027 25.818
1549 N N SER 197 -3.88 2.169 24.614
1550 CA C SER 197 -3.069 2.803 23.586
1551 C C SER 197 -3.538 2.374 22.188
1552 O O SER 197 -4.273 1.438 22.02
1553 CB C SER 197 -1.592 2.398 23.74
1554 OG O SER 197 -1.333 1.075 23.319
1555 N N LEU 198 -2.987 3.087 21.209
1556 CA C LEU 198 -2.981 2.543 19.857
1557 C C LEU 198 -2.242 1.223 19.877
1558 O O LEU 198 -1.215 1.076 20.584
1559 CB C LEU 198 -2.284 3.485 18.907
1560 CG C LEU 198 -2.835 4.875 18.773
1561 CD1 C LEU 198 -1.933 5.697 17.857
1562 CD2 C LEU 198 -4.271 4.855 18.287
1563 N N THR 199 -2.663 0.261 19.081
1564 CA C THR 199 -2.003 -1.023 19.011
1565 C C THR 199 -0.987 -1.108 17.857
1566 O O THR 199 -0.377 -2.157 17.672
1567 CB C THR 199 -2.973 -2.186 18.893
1568 OG1 O THR 199 -3.567 -2.143 17.606
1569 CG2 C THR 199 -4.052 -2.185 19.986
1570 N N THR 200 -0.822 -0.022 17.141
1571 CA C THR 200 0.202 0.078 16.114
1572 C C THR 200 1.041 1.29 16.405
1573 O O THR 200 0.553 2.261 17.023
1574 CB C THR 200 -0.388 0.242 14.721
1575 OG1 O THR 200 -1.182 1.441 14.612
1576 CG2 C THR 200 -1.237 -0.959 14.366
1577 N N PRO 201 2.292 1.293 15.977
1578 CA C PRO 201 3.105 2.504 16.073
1579 C C PRO 201 2.324 3.693 15.527
1580 O O PRO 201 1.675 3.584 14.505
1581 CB C PRO 201 4.344 2.149 15.224
1582 CG C PRO 201 4.473 0.67 15.45
1583 CD C PRO 201 3.054 0.194 15.373
1584 N N PRO 202 2.343 4.828 16.214
1585 CA C PRO 202 3.249 5.173 17.314
1586 C C PRO 202 2.845 4.748 18.716
1587 O O PRO 202 3.502 5.19 19.666
1588 CB C PRO 202 3.315 6.713 17.169
1589 CG C PRO 202 1.956 7.091 16.703
1590 CD C PRO 202 1.603 6.001 15.725
1591 N N LEU 203 1.807 3.934 18.877
1592 CA C LEU 203 1.529 3.257 20.16
1593 C C LEU 203 1.163 4.279 21.24
1594 O O LEU 203 1.3 4.022 22.428
1595 CB C LEU 203 2.683 2.367 20.629
1596 CG C LEU 203 3.027 1.239 19.677
1598 CD2 C LEU 203 1.944 0.219 19.539
1599 N N LEU 204 0.614 5.411 20.828
1600 CA C LEU 204 0.338 6.503 21.76
1601 C C LEU 204 -0.749 6.089 22.742
1602 O O LEU 204 -1.729 5.426 22.419
1603 CB C LEU 204 -0.114 7.745 20.99
1604 CG C LEU 204 0.984 8.323 20.093
1605 CD1 C LEU 204 0.434 9.388 19.161
1616 N N CYS 206 -3.498 7.08 24.286
1618 C C CYS 206 -5.929 7.448 24.001
1621 SG S CYS 206 -4.223 7.897 21.323
1622 N N VAL 207 -6.051 6.13 24.198
1623 CA C VAL 207 -7.277 5.409 23.867
1624 C C VAL 207 -8.038 4.986 25.081
1625 O O VAL 207 -7.499 4.296 25.967
1626 CB C VAL 207 -7 4.178 22.999
1627 CG1 C VAL 207 -8.295 3.47 22.649
1628 CG2 C VAL 207 -6.235 4.516 21.739
1637 CA C TRP 209 -10.89 1.006 24.854
1640 CB C TRP 209 -9.898 -0.155 25.036
1641 CG C TRP 209 -8.769 -0.006 24.085
1642 CD1 C TRP 209 -7.564 0.574 24.268
1643 CD2 C TRP 209 -8.819 -0.424 22.722
1644 NE1 N TRP 209 -6.845 0.546 23.116
1645 CE2 C TRP 209 -7.599 -0.065 22.157
1646 CE3 C TRP 209 -9.796 -1.063 21.949
1647 CZ2 C TRP 209 -7.323 -0.325 20.826
1648 CZ3 C TRP 209 -9.51 -1.326 20.647
1649 CH2 C TRP 209 -8.286 -0.963 20.118
1934 C C ASN 244 -2.032 -7.699 12.872
1935 O O ASN 244 -2.67 -6.655 12.989
1941 CA C TRP 245 -2.149 -8.222 15.284
1942 C C TRP 245 -0.944 -8.139 16.2
1954 N N ARG 246 -1.069 -7.248 17.177
1955 CA C ARG 246 -0.148 -7.157 18.273
1958 CB C ARG 246 -0.102 -5.701 18.782
1959 CG C ARG 246 1.006 -5.474 19.791
1960 CD C ARG 246 0.932 -4.124 20.456
1963 NH1 N ARG 246 1.38 -2.029 22.355
2088 ZN ZN ZN 301 -6.72 -1.684 15.288`;
const ligandBonds = [[0,6],[0,11],[0,12],[1,5],[1,7],[1,12],[2,3],[2,7],[2,10],[4,11],[5,6],[8,11],[9,11]];

import { checkpoint } from "./poses-model.mjs";

const source = "https://www.rcsb.org/structure/3HS4";
const method = "Local rigid-body sampling around the deposited pose with a fixed receptor. Lower geometric penalties indicate fewer steric overlaps and a more plausible zinc–nitrogen distance. Scores use arbitrary units.";

function decode(table) {
  return table.split("\n").map(line => {
    const [serial, name, element, code, number, x, y, z] = line.split(" ");
    return {serial: Number(serial), name, element, residue: code + " " + number, chain: "A", x: Number(x), y: Number(y), z: Number(z)};
  });
}

const ligand = decode(ligandTable);
const pocket = decode(pocketTable);
const zinc = pocket.find(atom => atom.element === "ZN");
const donorIndex = ligand.findIndex(atom => atom.name === "N1");
const center = ["x", "y", "z"].map(key => ligand.reduce((sum, atom) => sum + atom[key], 0) / ligand.length);
const featureAtoms = checkpoint.ligandNames.map(name => ligand.findIndex(atom => atom.name === name));
const featureAnchors = checkpoint.receptorSerials.map(serial => pocket.find(atom => atom.serial === serial));
const round = value => Number(value.toFixed(4));
const radii = {C: 1.70, N: 1.55, O: 1.52, S: 1.80};
const separation2 = (a, b) => (a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2;

// Precompute a conservative neighbor list. A body rotation of at most 0.85
// radians moves each atom by at most 2*r*sin(0.85/2); translation adds 1.6√3.
const neighbors = ligand.map(atom => {
  const radius = Math.hypot(atom.x - center[0], atom.y - center[1], atom.z - center[2]);
  const reach = 4.5 + 2 * radius * Math.sin(0.85 / 2) + 1.6 * Math.sqrt(3);
  return pocket.filter(p => p !== zinc && separation2(atom, p) < reach ** 2).map(p => ({
    atom: p,
    contact: 0.82 * (radii[atom.element] + radii[p.element])
  }));
});

function geometricScore(atoms) {
  let clashes = 0;
  let penalty = 0;
  let contactPairs = 0;
  let nearest2 = Infinity;
  for (let i = 0; i < atoms.length; i++) {
    const a = atoms[i];
    for (const {atom, contact} of neighbors[i]) {
      const d2 = separation2(a, atom);
      nearest2 = Math.min(nearest2, d2);
      if (d2 > 20.25) continue;
      contactPairs++;
      if (d2 < contact * contact) {
        const overlap = contact - Math.sqrt(d2);
        penalty += 12 * overlap * overlap;
        if (overlap > 0.35) clashes++;
      }
    }
  }
  const zincDistance = Math.sqrt(separation2(atoms[donorIndex], zinc));
  // The designated sulfonamide N coordinates the deposited metal. Other
  // ligand atoms approaching the zinc too closely also incur a penalty.
  for (let i = 0; i < atoms.length; i++) {
    if (i === donorIndex) continue;
    const d2 = separation2(atoms[i], zinc);
    if (d2 < 2.5 ** 2) {
      penalty += 12 * (2.5 - Math.sqrt(d2)) ** 2;
      if (d2 < 2.15 ** 2) clashes++;
    }
  }
  penalty += 4 * (zincDistance - 2.0) ** 2;
  return {score: penalty, clashes, nearestContact: Math.sqrt(nearest2), zincDistance, contactPairs};
}

function neuralEstimate(atoms) {
  let features = [];
  for (const index of featureAtoms) {
    for (const anchor of featureAnchors) features.push(Math.sqrt(separation2(atoms[index], anchor)));
  }
  features = features.map((value, i) => (value - checkpoint.mean[i]) / checkpoint.std[i]);
  for (const [k, layer] of checkpoint.layers.entries()) {
    const output = layer.bias.slice();
    for (let i = 0; i < features.length; i++) {
      for (let j = 0; j < output.length; j++) output[j] += features[i] * layer.weights[i][j];
    }
    features = k < 2 ? output.map(v => Math.max(v, 0)) : output;
  }
  return Math.max(features[0], 0);
}

function neuralModelCard() {
  return {
    id: "3hs4-pose-error-mlp-v1",
    title: "Fixed-complex neural pose-error estimate",
    units: "Å",
    estimator: "25 contact distances → 24 ReLU units → 12 ReLU units → predicted RMSD",
    training: "12,000 seeded rigid displacements of AZM 701 around the 3HS4 reference, labeled by the ligand heavy-atom RMSD in the receptor frame.",
    evaluation: "2,500 separately seeded displacements of the same complex. This measures interpolation within one rigid-body sampling distribution. Transfer to new compounds, targets or binding affinities is untested.",
    seeds: {training: 3101, test: 9049, optimization: 5023},
    metrics: {...checkpoint.metrics}
  };
}

function rmsd(a, b) {
  return Math.sqrt(a.reduce((sum, atom, i) => sum + separation2(atom, b[i]), 0) / a.length);
}

function describePose(id, label, kind, atoms, geometry) {
  return {
    id, label, kind, score: round(geometry.score), rmsd: round(rmsd(atoms, ligand)),
    neuralRmsd: round(neuralEstimate(atoms)), clashes: geometry.clashes,
    nearestContact: round(geometry.nearestContact), zincDistance: round(geometry.zincDistance),
    contactPairs: geometry.contactPairs, atoms: atoms.map(atom => ({...atom}))
  };
}

export function poseReference() {
  const reference = describePose("3hs4-a-701", "Deposited AZM 701", "experimental", ligand, geometricScore(ligand));
  return {
    ...reference, title: "Human carbonic anhydrase II · acetazolamide",
    pdbId: "3HS4", resolutionAngstrom: 1.1, source,
    publication: "https://doi.org/10.1107/S1744309109036665",
    method: "X-ray diffraction", ligand: reference.atoms.map(atom => ({...atom})),
    pocket: pocket.map(atom => ({...atom})), center: [...center], bonds: ligandBonds.map(bond => [...bond]),
    selection: "Chain A, AZM 701. The pocket includes protein and zinc heavy atoms within 9 Å of a deposited ligand atom. Blank or A alternate locations were retained. Water, glycerol and other AZM copies are excluded.",
    neuralModel: neuralModelCard()
  };
}

function seededRandom(seed) {
  let state = seed >>> 0;
  return () => {
    state = (state + 0x6d2b79f5) >>> 0;
    let bits = Math.imul(state ^ (state >>> 15), state | 1);
    bits ^= bits + Math.imul(bits ^ (bits >>> 7), bits | 61);
    return ((bits ^ (bits >>> 14)) >>> 0) / 4294967296;
  };
}

function propose(random) {
  const azimuth = random() * 2 * Math.PI;
  const az = 2 * random() - 1;
  const horizontal = Math.sqrt(1 - az * az);
  const ax = horizontal * Math.cos(azimuth);
  const ay = horizontal * Math.sin(azimuth);
  const draw = random();
  const scale = draw < 0.2 ? 0.2 : draw < 0.5 ? 0.5 : 1;
  const angle = (2 * random() - 1) * 0.85 * scale;
  const cos = Math.cos(angle), sin = Math.sin(angle);
  const shift = center.map(c => c + (2 * random() - 1) * 1.6 * scale);
  return ligand.map(atom => {
    const x = atom.x - center[0], y = atom.y - center[1], z = atom.z - center[2];
    const dot = (ax * x + ay * y + az * z) * (1 - cos);
    return {...atom,
      x: shift[0] + x * cos + (ay * z - az * y) * sin + ax * dot,
      y: shift[1] + y * cos + (az * x - ax * z) * sin + ay * dot,
      z: shift[2] + z * cos + (ax * y - ay * x) * sin + az * dot
    };
  });
}

function checkInteger(value, min, max, label) {
  if (!Number.isSafeInteger(value) || value < min || value > max) {
    throw new RangeError(label + " must be an integer between " + min + " and " + max + ".");
  }
}

export function comparePoses({seed = 17, samples = 240, limit = 6} = {}) {
  checkInteger(seed, 0, 4294967295, "Seed");
  checkInteger(samples, 1, 1500, "Samples");
  checkInteger(limit, 1, 12, "Limit");
  const random = seededRandom(seed);
  const candidates = Array.from({length: samples}, (_, i) => {
    const atoms = propose(random);
    return {id: "draw-" + (i + 1), atoms, geometry: geometricScore(atoms)};
  });
  candidates.sort((a, b) => a.geometry.score - b.geometry.score);
  const poses = [];
  for (const candidate of candidates) {
    if (poses.some(previous => rmsd(candidate.atoms, previous.atoms) < 0.25)) continue;
    poses.push(describePose(candidate.id, "Pose " + (poses.length + 1), "calculated", candidate.atoms, candidate.geometry));
    if (poses.length >= limit) break;
  }
  const neuralOrder = [...poses].sort((a, b) => a.neuralRmsd - b.neuralRmsd);
  poses.forEach(pose => { pose.neuralRank = neuralOrder.indexOf(pose) + 1; });
  return {
    reference: poseReference(), poses, source, method, parameters: {seed, samples, limit},
    neuralModel: neuralModelCard(),
    scoreDetails: "Geometric penalty equals 12 × squared soft steric overlaps plus 4 × squared deviation of N1–Zn from 2.0 Å. Distinct candidates differ by at least 0.25 Å RMSD. Neural rank compares the selected candidates. Closest contact excludes zinc, which is reported separately.",
    limitations: "Reference-informed local redocking keeps the deposited ligand conformation and receptor fixed. Solvent and glycerol are omitted. RMSD uses deposited atom names without symmetry correction. Pose rankings describe geometry and cannot establish binding affinity, pharmacological activity or clinical utility."
  };
}

