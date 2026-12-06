// Rebuild the offline reference from the downloaded 1TUP, 1URN and P69905 PDB files.
// Usage: node complexes-prepare.mjs /directory/with/pdb/files /path/to/complexes-reference.mjs
import { readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { createHash } from 'node:crypto';

const [input, output] = process.argv.slice(2);
const data = {};

function readAtoms(id, chains) {
  const buffer = readFileSync(join(input, id + '.pdb'));
  const atoms = [];
  const seen = new Set();
  for (const line of buffer.toString('ascii').split(/\r?\n/)) {
    if (!line.startsWith('ATOM  ')) continue;
    const chain = line.slice(21,22);
    const alt = line.slice(16,17);
    const name = line.slice(12,16).trim();
    const element = line.slice(76,78).trim();
    if (!chains.includes(chain) || ![' ', 'A'].includes(alt) || ['H','D'].includes(element) || Number(line.slice(54,60)) <= 0) continue;
    const index = Number(line.slice(22,26));
    const insertion = line.slice(26,27).trim();
    const key = [chain, index, insertion, name].join('/');
    if (seen.has(key)) throw new Error('Ambiguous atom ' + key);
    seen.add(key);
    atoms.push({name,chain,index,insertion,residue:line.slice(17,20).trim(),
      x:Number(line.slice(30,38)),y:Number(line.slice(38,46)),z:Number(line.slice(46,54)),
      b:Number(line.slice(60,66))});
  }
  return {atoms, sha256:createHash('sha256').update(buffer).digest('hex')};
}

function row(atom) {
  return [atom.chain, atom.index + atom.insertion, atom.residue, atom.name, atom.x, atom.y, atom.z, atom.b].join(' ');
}

for (const [id,proteinChain,nucleicChains] of [['1TUP','B','EF'],['1URN','A','P']]) {
  const {atoms,sha256} = readAtoms(id,proteinChain+nucleicChains);
  const prot = atoms.filter(atom => atom.chain === proteinChain);
  const nuc = atoms.filter(atom => atom.chain !== proteinChain);
  const boundary = new Set();
  for (const a of prot) {
    for (const b of nuc) {
      const d2 = (a.x-b.x)**2+(a.y-b.y)**2+(a.z-b.z)**2;
      if (d2 <= 36) {
        boundary.add(a);
        boundary.add(b);
      }
    }
  }
  const trace = atoms.filter(a => a.chain === proteinChain ? a.name === 'CA' : a.name === "C4'");
  data[id] = {sha256,trace:trace.map(row).join('\n'),interface:[...boundary].map(row).join('\n')};
}

const {atoms,sha256} = readAtoms('P69905','A');
data.P69905 = {sha256,trace:atoms.filter(a => a.name === 'CA').map(row).join('\n')};
writeFileSync(output,'// Derived coordinate subsets. Provenance, licensing, and selection details are in complexes.mjs.\nexport const snapshots = '+JSON.stringify(data,null,2)+';\n');
