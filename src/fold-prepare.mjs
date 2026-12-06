// node fold-prepare.mjs <directory containing fold-ID.pdb and fold-ACCESSION.fasta> <output-directory>
import {readFileSync, writeFileSync} from 'node:fs';
import {join} from 'node:path';
import {createHash} from 'node:crypto';

const [inputs, output] = process.argv.slice(2);
const letter = Object.fromEntries('ALA:A ARG:R ASN:N ASP:D CYS:C GLU:E GLN:Q GLY:G HIS:H ILE:I LEU:L LYS:K MET:M PHE:F PRO:P SER:S THR:T TRP:W TYR:Y VAL:V'.split(' ').map(pair=>pair.split(':')));
const model = {sequences:{}, templates:{}, pocket:{}};
const validation = {};
function source(id, ext) {
  const bytes = readFileSync(join(inputs,'fold-'+id+'.'+ext));
  return {text:bytes.toString('ascii'),sha256:createHash('sha256').update(bytes).digest('hex')};
}
for (const id of ['P00915','P00918']) {
  const {text,sha256} = source(id,'fasta');
  model.sequences[id]={sequence:text.trim().split(/\r?\n/).slice(1).join(''),sha256};
}
for (const id of ['3D0N','3MDZ','3HS4','1AZM']) {
  const {text,sha256}=source(id,'pdb');
  const tags=new Set(text.split(/\r?\n/).filter(line=>line.startsWith('SEQADV')&&line.includes('EXPRESSION TAG')&&line[16]==='A')
    .map(line=>line.slice(18,23).trim().replace(/\s/g,'')));
  const atoms=[];
  const taken=new Set();
  let zinc;
  for (const line of text.split(/\r?\n/)) {
    if ((!line.startsWith('ATOM  ') && !line.startsWith('HETATM')) || line[21]!=='A' || ![' ','A'].includes(line[16])) continue;
    const name=line.slice(12,16).trim(), res=line.slice(17,20).trim();
    const pos=line.slice(22,27).trim().replace(/\s/g,'');
    if(tags.has(pos)) continue;
    const xyz=[30,38,46].map(k=>Number(line.slice(k,k+8)));
    const el=line.slice(76,78).trim();
    if (res==='ZN'&&el==='ZN') { zinc=xyz; continue; }
    if (!letter[res]||!line.startsWith('ATOM  ')||el==='H'||el==='D'||Number(line.slice(54,60))===0) continue;
    const key=pos+'/'+name;
    if (taken.has(key)) continue;
    taken.add(key);
    atoms.push({res,name,pos,xyz,el});
  }
  const ca=atoms.filter(a=>a.name==='CA');
  const row=a=>[a.pos,letter[a.res],...a.xyz].join(' ');
  const snapshot={trace:ca.map(row).join('\n'),sha256};
  if (id==='3D0N'||id==='3MDZ') model.templates[id]=snapshot;
  else validation[id]=snapshot;
  if (id==='3D0N') {
    const pocket=atoms.filter(a=>Math.hypot(...a.xyz.map((x,k)=>x-zinc[k]))<=26);
    model.pocket={zinc,atoms:pocket.map(a=>[a.pos,a.name,a.el,...a.xyz].join(' ')).join('\n')};
  }
}
for (const [file,object] of [['fold-data',model],['fold-validation-data',validation]]) {
  writeFileSync(join(output,file+'.mjs'),'// Derived from cited UniProt and PDB records. Rebuild with fold-prepare.mjs.\nexport default '+JSON.stringify(object,null,2)+';\n');
}
