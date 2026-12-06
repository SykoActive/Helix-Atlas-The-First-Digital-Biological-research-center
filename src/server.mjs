import {referenceCatalog,analyzeSequence,getStructure,analyzeDynamics} from './molecular.mjs';
import {inspectComplex,complexCatalog,predictedStructure} from './complexes.mjs';
import {listCompounds,describeCompound,convertCompound,convertMoleculeFile,prepareDataset,predictProperty} from './chemistry.mjs';
import {searchAlcohols} from './alcohol-design.mjs';
import {comparePoses} from './poses.mjs';
import {predictProteinFlexibility} from './flexibility.mjs';
import {foldTeachingRna,rnaCatalog} from './rna.mjs';
import {compareLigands} from './ligand-comparison.mjs';
import {discoveryCatalog,computeFold,computeDock,compareDockingRuns,foldSummary,dockSummary} from './discovery.mjs';

const legacyUri='ui://helix-atlas/laboratory',uri=legacyUri+'/'+LAB_RELEASE,mimeType='text/html;profile=mcp-app',release='1.2.0';
const chunks=LAB_CHUNKS,shell=LAB_SHELL;
let standaloneDocument;
function documentHtml(){
  if(!standaloneDocument){
    const bytes=new Blob(chunks.map(part=>Uint8Array.from(atob(part),c=>c.charCodeAt(0))));
    standaloneDocument=new Response(bytes.stream().pipeThrough(new DecompressionStream('gzip'))).text()
      .catch(error=>{standaloneDocument=undefined;throw error;});
  }
  return standaloneDocument;
}
const info={name:'helix-atlas',title:'Helix Atlas',version:release};
const modes=['structure','discovery','sequence','folding','dynamics','poses','compounds','datasets','properties','design','notebook','methods'];
const formats=['smiles','sdf','mol','csv','json'];
const choice=(values,description)=>({type:'string',enum:values,description});
const num=(min,max,integer=false)=>({type:integer?'integer':'number',minimum:min,maximum:max});
const str=(maxLength)=>({type:'string',maxLength});
const tool=(name,title,description,properties,run,required=[])=>({name,title,description,inputSchema:{type:'object',properties,required,additionalProperties:false},annotations:{readOnlyHint:true,destructiveHint:false,idempotentHint:true,openWorldHint:false},run});
const compoundIds=listCompounds().map(c=>c.id);
const ids=choice(compoundIds,'Compound from the bundled reference library.');
const foldInputs={target:choice(['CA1','CA2'],'Human carbonic anhydrase I or II.'),mode:choice(['consensus','single'],'Comparative folding method. Consensus combines two homolog templates.')};
const dockingInputs={...foldInputs,receptor:choice(['computed-fold','experimental'],'Receptor coordinates. Defaults to the newly computed comparative model.'),ligand:choice(['acetazolamide','brinzolamide'],'Input ideal conformer.'),seed:num(0,4294967295,true),samples:num(50,1200,true),limit:num(1,8,true)};
const detail=choice(['summary','coordinates'],'Return numeric results, or also include the coordinates used by the interactive workspace.');
const registry=[
  tool('open_laboratory','Open Helix Atlas','Open the interactive digital laboratory and lab notebook.',{view:choice(modes,'Initial workspace.')},a=>({name:'Helix Atlas',view:a.view??'structure',version:release})),
  tool('read_laboratory_bundle','Load a laboratory component','Read a fixed part of the signed-in laboratory interface.',{release:choice([LAB_RELEASE],'Immutable laboratory build.'),index:num(0,chunks.length-1,true)},({index})=>({release:LAB_RELEASE,index,total:chunks.length,encoding:'gzip+base64',sha256:LAB_SHA256,data:chunks[index]}),['release','index']),
  tool('list_reference_data','List research references','List the available sequences, structures, teaching RNAs and chemical references.',{},()=>({sequences:referenceCatalog(),complexes:complexCatalog(),aiStructure:{id:'P69905',name:'Hemoglobin subunit alpha',source:'AlphaFold DB'},bindingComplexes:[{id:'3HS4',target:'Human carbonic anhydrase II',ligand:'Acetazolamide'},{id:'4M2R',target:'Human carbonic anhydrase II',ligand:'Brinzolamide'}],chemicals:listCompounds(),rna:rnaCatalog()})),
  tool('inspect_structure','Inspect a molecular structure','Inspect a deposited structure, an archived AI prediction, or a protein–nucleic acid interface. Select coordinates to include the trace.',{id:choice(['ubiquitin','1TUP','1URN','P69905'],'Reference accession.'),cutoff:num(3,5),coordinates:{type:'boolean'},maxContacts:num(1,100,true)},a=>{
    const id=a.id??'ubiquitin';const r=id==='ubiquitin'?getStructure():id==='P69905'?predictedStructure(id):inspectComplex(id,a.cutoff??4);
    const {points,links,contacts,...meta}=r;return {...meta,...(a.coordinates?{points,links}:{}),...(contacts?{contactCount:contacts.length,contacts:contacts.slice(0,a.maxContacts??12)}:{})};
  }),
  tool('analyze_sequence','Analyze a reference sequence','Measure sequence composition, repeated words with positions, and Shannon entropy.',{id:choice(referenceCatalog().map(s=>s.id),'Reference sequence.')},a=>analyzeSequence(a.id)),
  tool('predict_protein_flexibility','Predict residue flexibility','Estimate within-chain B-factor z-scores for human CA I or II from a newly computed comparative fold. A fixed ridge model learns from two separate human homologs and reports a held-out target benchmark.',{...foldInputs,detail:choice(['summary','profile'],'Return benchmark and highest estimated residues or the full profile.')},a=>{
    const result=predictProteinFlexibility(a);
    if(a.detail==='profile')return result;
    const {profile,...summary}=result;return {...summary,highestPredictions:[...profile].sort((p,q)=>q.predictedZ-p.predictedZ).slice(0,8)};
  },['target']),
  tool('fold_teaching_rna','Predict RNA secondary structure','Calculate a maximum-pair fold, dot-bracket structure, and count of tied optima on teaching RNA.',{id:choice(rnaCatalog().map(s=>s.id),'Teaching RNA.'),allowWobble:{type:'boolean'}},foldTeachingRna),
  tool('simulate_motion','Simulate ubiquitin relaxation','Compare normalized harmonic fluctuations with crystallographic B factors and inspect a 25-frame relaxation curve.',{cutoff:num(6,12),frame:num(0,24,true)},a=>{
    const r=analyzeDynamics('ubiquitin',{cutoff:a.cutoff??7});const {frames,...rest}=r;return {...rest,frames:frames.map(({points,...f})=>f),...(a.frame===undefined?{}:{selectedFrame:frames[a.frame]})};
  }),
  tool('compare_binding_poses','Generate and score binding poses','Run reproducible local rigid-body redocking of acetazolamide in human carbonic anhydrase II. Compare geometric rankings and a same-complex neural pose-error score.',{seed:num(0,4294967295,true),samples:num(1,1500,true),limit:num(1,12,true)},a=>{
    const r=comparePoses(a);return {reference:{id:r.reference.id,title:r.reference.title,source:r.reference.source,resolutionAngstrom:r.reference.resolutionAngstrom,zincDistance:r.reference.zincDistance},parameters:r.parameters,poses:r.poses.map(({atoms,...pose})=>pose),neuralModel:r.neuralModel,method:r.method,limitations:r.limitations,scoreDetails:r.scoreDetails};
  }),
  tool('compare_reference_ligands','Compare bound reference ligands','Compare experimentally observed coordination geometry across ligands deposited with human carbonic anhydrase II.',{cutoff:num(3,5)},a=>compareLigands(a)),
  tool('describe_compound','Calculate compound descriptors','Calculate graph-derived properties and return the 2D atoms and bonds for a reference compound.',{id:ids},a=>describeCompound(a.id),['id']),
  tool('convert_compound','Convert a molecular record','Convert a reference compound by ID or transform a supported single-record chemical file using a verified reference identity.',{id:ids,inputFormat:choice(formats,'Source molecular format.'),input:str(131072),outputFormat:choice(formats,'Desired output format.')},a=>{
    if((a.id!==undefined)===(a.input!==undefined))throw Error('Specify a compound ID or one input record.');
    const format=a.outputFormat??'sdf';if(a.input!==undefined&&!a.inputFormat)throw Error('Specify an input format.');
    if(a.id!==undefined&&a.inputFormat!==undefined)throw Error('Input format applies to file input.');
    return {format,content:a.id!==undefined?convertCompound(a.id,format):convertMoleculeFile(a.input,a.inputFormat,format)};
  }),
  tool('prepare_chemistry_dataset','Prepare a dataset','Resolve identifiers and recognized SMILES, deduplicate compounds and export recomputed descriptors with a row-level issue report.',{input:str(32000)},a=>prepareDataset(a.input),['input']),
  tool('predict_compound_property','Predict a compound property','Fit a carbon-count regression for the normal boiling point of a straight-chain primary alcohol. Includes held-out errors, comparison to reference and baseline.',{id:ids,trainingIds:{type:'array',minItems:4,maxItems:10,items:ids}},a=>predictProperty(a.id,a.trainingIds),['id']),
  tool('explore_molecular_candidates','Explore chemical structures','Search C1–C10 linear alcohols by mass or generate C1–C8 alcohol graphs using a mass and carbon branching objective.',{mode:choice(['linear','branched'],'Defaults to the original linear homolog search.'),targetMass:num(1,1000),tolerance:num(0,1000),limit:num(1,10,true),targetBranches:num(0,3,true),branchWeight:num(0,10),budget:num(1,200,true)},searchAlcohols),
  tool('list_fold_dock_inputs','List fold and dock inputs','List supported protein sequences, template modes, receptor sources, ideal ligand conformers and search settings.',{},discoveryCatalog),
  tool('predict_protein_fold','Predict a new protein fold','Compute a comparative protein fold from a curated human sequence and independent homolog structures. Return validation against an experimental structure.',{...foldInputs,detail},computeFold,['target']),
  tool('dock_candidate','Dock a candidate molecule','Search a metal-binding pocket using an independent ligand conformer and a selected computed or experimental receptor. Return diverse candidate poses and their geometry.',{...dockingInputs,detail},computeDock,['target','ligand']),
  tool('compare_docking_runs','Compare folding and docking results','Recompute two to four user-selected target, model and ligand combinations. Compare their geometry and rank candidates sharing a receptor.',{runs:{type:'array',minItems:2,maxItems:4,items:{type:'object',properties:dockingInputs,required:['target','ligand'],additionalProperties:false}}},compareDockingRuns,['runs'])
];
registry[0]._meta={ui:{resourceUri:uri},'openai/outputTemplate':uri,'openai/ui':{entrypoints:[{type:'global'}]}};
registry.find(t=>t.name==='read_laboratory_bundle')._meta={ui:{visibility:['app']},'openai/widgetAccessible':true};
for(const name of ['predict_protein_fold','dock_candidate']) registry.find(t=>t.name===name)._meta={ui:{visibility:['model','app']},'openai/widgetAccessible':true};
const capabilities={tools:{},resources:{},extensions:{'io.modelcontextprotocol/ui':{mimeTypes:[mimeType]}}};
function validate(value,schema,label){
  if(schema.type==='object'){
    if(!value||typeof value!=='object'||Array.isArray(value))throw Error('Expected an input object.');
    for(const k of Object.keys(value)){if(!Object.hasOwn(schema.properties,k))throw Error('Unsupported input field.');validate(value[k],schema.properties[k],k);}
    for(const k of schema.required)if(!Object.hasOwn(value,k))throw Error('Required input: '+k);
  }else if(schema.type==='array'){
    if(!Array.isArray(value)||value.length<schema.minItems||value.length>schema.maxItems)throw Error('Invalid selection for '+label+'.');
    value.forEach(x=>validate(x,schema.items,label));
  }else if(schema.type==='number'||schema.type==='integer'){
    if(!Number.isFinite(value)||value<schema.minimum||value>schema.maximum||(schema.type==='integer'&&!Number.isInteger(value)))throw Error(label+' must be '+(schema.type==='integer'?'an integer ':'')+'between '+schema.minimum+' and '+schema.maximum+'.');
  }else if(typeof value!==schema.type||(schema.enum&&!schema.enum.includes(value))||(schema.maxLength&&value.length>schema.maxLength))throw Error('Invalid '+label+'.');
}
const json=(v,status=200)=>Response.json(v,{status,headers:{'cache-control':'no-store','x-content-type-options':'nosniff'}});
const rpcError=(id,code,message)=>json({jsonrpc:'2.0',id:id??null,error:{code,message}});
const modernProtocol='2026-07-28';
const legacyProtocols=['2025-11-25','2025-06-18','2025-03-26'];
const cacheableMethods=new Set(['server/discover','tools/list','resources/list','resources/templates/list','resources/read']);
export default {async fetch(request){
  const {pathname,origin}=new URL(request.url);
  if(pathname==='/'&&(request.method==='GET'||request.method==='HEAD'))return new Response(request.method==='HEAD'?null:await documentHtml(),{headers:{'content-type':'text/html;charset=utf-8','x-content-type-options':'nosniff','referrer-policy':'no-referrer'}});
  const webOperation=pathname==='/api/folds'?'predict_protein_fold':pathname==='/api/docking'?'dock_candidate':undefined;
  if(pathname!=='/mcp'&&!webOperation)return new Response('Not found',{status:404});
  if(request.method!=='POST')return new Response('Use POST',{status:405,headers:{Allow:'POST'}});
  const callerOrigin=request.headers.get('origin');
  if(callerOrigin&&![origin,'https://chatgpt.com','https://chat.openai.com'].includes(callerOrigin))return new Response('Unsupported origin',{status:403});
  if(Number(request.headers.get('content-length'))>280000)return new Response('Request too large',{status:413});
  let body;try{const raw=await request.text();if(raw.length>(webOperation?2048:280000))return new Response('Request too large',{status:413});body=JSON.parse(raw);}catch{return webOperation?json({error:'Invalid JSON'},400):rpcError(null,-32700,'Invalid JSON');}
  if(webOperation){
    const spec=registry.find(t=>t.name===webOperation);
    try{validate(body,spec.inputSchema,'input');return json(spec.run({...body,detail:'coordinates'}));}
    catch(e){return json({error:e instanceof Error?e.message:'Calculation failed.'},400);}
  }
  if(!body||body.jsonrpc!=='2.0'||typeof body.method!=='string')return rpcError(null,-32600,'Invalid request');
  const {id,method,params={}}=body;let result;
  if(!params||typeof params!=='object'||Array.isArray(params))return rpcError(id,-32602,'Expected an object for params');
  const bodyVersion=params._meta?.['io.modelcontextprotocol/protocolVersion'];
  const headerVersion=request.headers.get('MCP-Protocol-Version');
  if(bodyVersion&&headerVersion&&bodyVersion!==headerVersion)
    return json({jsonrpc:'2.0',id:id??null,error:{code:-32020,message:'MCP-Protocol-Version disagrees with the request body.'}},400);
  const requested=bodyVersion??headerVersion;
  if(requested&&requested!==modernProtocol&&!legacyProtocols.includes(requested))
    return json({jsonrpc:'2.0',id:id??null,error:{code:-32022,message:'Unsupported protocol version',data:{supported:[modernProtocol,...legacyProtocols],requested}}},400);
  const modern=method==='server/discover'||(method!=='initialize'&&requested===modernProtocol);
  switch(method){
    case 'server/discover':result={supportedVersions:[modernProtocol,...legacyProtocols],capabilities,_meta:{'io.modelcontextprotocol/serverInfo':info}};break;
    case 'initialize':result={protocolVersion:legacyProtocols.includes(params.protocolVersion)?params.protocolVersion:legacyProtocols[0],capabilities,serverInfo:info};break;
    case 'notifications/initialized':case 'notifications/cancelled':return new Response(null,{status:202});
    case 'ping':result={};break;
    case 'tools/list':result={tools:registry.map(({run,...spec})=>spec)};break;
    case 'resources/list':result={resources:[{uri,name:'Helix Atlas workbench',mimeType}]};break;
    case 'resources/templates/list':result={resourceTemplates:[]};break;
    case 'resources/read':if(params.uri!==uri&&params.uri!==legacyUri)return rpcError(id,-32602,'Unknown resource');result={contents:[{uri:params.uri,mimeType,text:shell,_meta:{ui:{csp:{connectDomains:[],resourceDomains:[]}},'openai/ui':{availableDisplayModes:['fullscreen','inline'],preferredDisplayMode:'fullscreen'}}}]};break;
    case 'tools/call':{
      const spec=registry.find(t=>t.name===params?.name);
      if(!spec)return rpcError(id,-32602,'Unknown tool');
      try{const args=params.arguments===undefined?{}:params.arguments;validate(args,spec.inputSchema,'input');const value=spec.run(args);
        let message=value;
        if(spec.name==='read_laboratory_bundle')message={release:value.release,index:value.index,total:value.total};
        if(args.detail==='coordinates'&&spec.name==='predict_protein_fold')message=foldSummary(value);
        if(args.detail==='coordinates'&&spec.name==='dock_candidate')message=dockSummary(value);
        result={content:[{type:'text',text:JSON.stringify(message)}],structuredContent:value};}
      catch(e){result={isError:true,content:[{type:'text',text:e instanceof Error?e.message:'Analysis failed.'}]};}break;
    }
    default:return rpcError(id,-32601,'Unknown method');
  }
  if(modern){
    result.resultType='complete';
    if(cacheableMethods.has(method)){result.ttlMs=0;result.cacheScope='private';}
  }
  return json({jsonrpc:'2.0',id:id??null,result});
}};

