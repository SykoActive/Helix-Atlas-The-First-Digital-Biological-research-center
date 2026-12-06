import {calculateFold, foldCatalog, sequenceOf, unpackTrace, round} from './fold-model.mjs';
import {align, distance, superposition} from './fold-geometry.mjs';
import validationCoordinates from './fold-validation-data.mjs';

export {foldCatalog};

function validate(model) {
  const id=model.validationId, observed=unpackTrace(validationCoordinates[id]);
  const {map}=align(model.sequence,sequenceOf(observed));
  const predicted=[],experimental=[],indices=[];
  for(const p of model.points) {
    const r=observed[map[p.index-1]];
    if(!r||r.letter!==p.letter) continue;
    predicted.push([p.x,p.y,p.z]);experimental.push(r.xyz);indices.push(p.index);
  }
  const transform=superposition(predicted,experimental);
  const errors=predicted.map((v,i)=>distance(transform(v),experimental[i]));
  const rmsd=Math.sqrt(errors.reduce((sum,d)=>sum+d*d,0)/errors.length);
  const sorted=[...errors].sort((a,b)=>a-b),mid=Math.floor(errors.length/2);
  const median=(sorted[mid]+sorted[Math.floor((errors.length-1)/2)])/2;
  return {referenceId:id,matchedResidues:errors.length,rmsdAngstrom:round(rmsd),
    medianErrorAngstrom:round(median),within2AngstromPercent:round(errors.filter(d=>d<=2).length*100/errors.length,2),
    residueErrors:indices.map((index,i)=>({index,errorAngstrom:round(errors[i])})),
    method:'The finished Cα trace is superposed by least-squares proper rigid-body rotation and translation on every sequence-matched residue with a target X-ray coordinate. All matched points contribute to RMSD.',
    sourceUrl:'https://www.rcsb.org/structure/'+id};
}

export function predictFold(options={}) {
  const model=calculateFold(options);
  const validation=validate(model);
  const record={id:model.validationId,role:'held-out experimental geometry · chain A',url:validation.sourceUrl,
    sha256:validationCoordinates[model.validationId].sha256,license:'CC0 · wwPDB archive',licenseUrl:'https://creativecommons.org/publicdomain/zero/1.0/'};
  return {...model,sources:[...model.sources,record],validation};
}
