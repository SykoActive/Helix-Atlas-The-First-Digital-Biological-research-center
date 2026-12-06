// node flexibility-prepare.mjs <input folder> <output file>
// Reads the same fold-ID.pdb inputs as fold-prepare.mjs. Requires Node.js.
import fs from 'node:fs';
import path from 'node:path';
import {createHash} from 'node:crypto';

const [directory,output]=process.argv.slice(2);
const labels={};
for(const id of ['3D0N','3MDZ','1AZM','3HS4']){
  const bytes=fs.readFileSync(path.join(directory,'fold-'+id+'.pdb'));
  const rows=bytes.toString('ascii').split(/\r?\n/);
  const factors={};
  for(const row of rows){
    if(!row.startsWith('ATOM  ')||row[21]!=='A'||row.slice(12,16).trim()!=='CA') continue;
    if(![' ','A'].includes(row[16])||Number(row.slice(54,60))<=0) continue;
    const position=row.slice(22,27).replace(/\s/g,'');
    if(!Object.hasOwn(factors,position)) factors[position]=Number(row.slice(60,66));
  }
  labels[id]={sha256:createHash('sha256').update(bytes).digest('hex'),factors};
}
fs.writeFileSync(output,'// Experimental C-alpha B factors (Å²), chain A, author residue numbering. wwPDB CC0.\nexport default '+JSON.stringify(labels)+';\n');
