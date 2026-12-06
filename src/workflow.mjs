// Run with Node.js 22+ using "node workflow.mjs" in the extracted workflow bundle.
import {getStructure, analyzeDynamics, analyzeSequence} from './molecular.mjs';
import {foldTeachingRna} from './rna.mjs';
import {inspectComplex,predictedStructure} from './complexes.mjs';
import {comparePoses} from './poses.mjs';
import {listCompounds,prepareDataset,predictProperty,exploreCandidates} from './chemistry.mjs';
import {computeFold,compareDockingRuns} from './discovery.mjs';

const motion=analyzeDynamics('ubiquitin',{cutoff:7});
const binding=comparePoses({seed:17,samples:240,limit:4});
const interfaceRecord=inspectComplex('1URN',4);
console.log(JSON.stringify({
  specimen:getStructure().name, sequence:analyzeSequence().metrics,
  fold:foldTeachingRna().dotBracket, motion:motion.metrics,
  lastFrameRmsd:motion.frames.at(-1).rmsd, complex:interfaceRecord.metrics,
  prediction:predictedStructure().metrics,
  comparativeFold:computeFold({target:'CA2',mode:'consensus'}).validation,
  discoveryRuns:compareDockingRuns({runs:['acetazolamide','brinzolamide'].map(ligand=>({target:'CA2',mode:'consensus',ligand,seed:17,samples:400}))}).runs,
  geometricRanking:binding.poses.map(({id,score,neuralRank})=>({id,score,neuralRank})),
  compoundCount:listCompounds().length, dataset:prepareDataset('ethanol\nCCO\nglycerol').summary,
  boilingPoint:predictProperty('ethanol').predicted, massSearch:exploreCandidates({targetMass:100}).best.name,
},null,2));

