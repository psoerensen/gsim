#!/usr/bin/env python3
"""Standalone YAML adapter to the shared gsim R/native workflow; no R runtime."""
import argparse,json,math,os,re,subprocess,sys,tempfile,time
from pathlib import Path
import yaml
class Loader(yaml.SafeLoader):pass
def mapping(loader,node):
 out={}
 for k,v in node.value:
  key=loader.construct_object(k)
  if not isinstance(key,str) or key in out:raise ValueError('YAML keys must be unique strings')
  out[key]=loader.construct_object(v,deep=True)
 return out
Loader.add_constructor(yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG,mapping)
def marker_free_wire(doc):
 allowed={'schema','output','relationship','animals','herd_size','generations',
          'traits','seed','phenotyped','records_per_individual','missing_rate',
          'maximum_memory_bytes','covariances','serial_residual','residual_structure','weighted_incidence','environment_pair_correlation','observation_precision','regression','pedigree_base','spatial','external_relationship','grouped_residuals'}
 required={'relationship','animals','traits','covariances'}
 if set(doc)-allowed or required-set(doc):
  raise ValueError('invalid marker-free settings or missing relationship, animals, traits or covariances')
 if doc['relationship'] not in ('pedigree','identity'):
  raise ValueError('relationship must be pedigree or identity')
 if 'output' in doc and (not isinstance(doc['output'],str) or not doc['output'].strip()):
  raise ValueError('output must be a nonempty directory path')
 traits=doc['traits']
 if (not isinstance(traits,list) or not 1<=len(traits)<=64 or
     any(not isinstance(t,str) or not re.fullmatch(r'[A-Za-z0-9_.-]+',t) or
         t in ('0','animal','record_id','cohort','visit') or
         ('weighted_incidence' in doc and t in ('contributor','contribution')) or
         ('observation_precision' in doc and
          (t=='measurement_scale' or t in {'precision_'+trait for trait in traits if isinstance(trait,str)}))
         or ('regression' in doc and t in ('period','site_visit'))
         or ('spatial' in doc and t in ('trial','field','row','column'))
         or ('grouped_residuals' in doc and t=='site')
         for t in traits) or
     len(set(traits))!=len(traits)):
  raise ValueError('traits must contain 1..64 distinct non-reserved identifiers')
 controls={'relationship':doc['relationship'],'traits':' '.join(traits)}
 for key in ('animals','herd_size','generations','seed','phenotyped','records_per_individual','maximum_memory_bytes'):
  if key in doc:
   value=doc[key]
   if type(value) is not int or not 0<=value<=2**53-1:
    raise ValueError(f'{key} must be a nonnegative exact integer')
   controls[key]=str(value)
 if 'missing_rate' in doc:
  missing=doc['missing_rate']
  if type(missing) not in (int,float) or not 0<=missing<1:
   raise ValueError('missing_rate must be in [0,1)')
  controls['missing_rate']=format(missing,'.17g')
 covariance=doc['covariances']
 required={'genetic'} if {'spatial','grouped_residuals'} & set(doc) else {'genetic','residual'}
 if (not isinstance(covariance,dict) or
     not required <= set(covariance) <= required | {'individual_environment','site_visit'}):
  raise ValueError('missing or unexpected marker-free covariance blocks')
 if 'serial_residual' in doc:
  serial=doc['serial_residual']
  if not isinstance(serial,dict):
   raise ValueError('serial_residual must declare a type and its parameter')
  kind=serial.get('type')
  parameter={'ar1':'correlation','exponential':'rate'}.get(kind) if isinstance(kind,str) else None
  if parameter is None or set(serial)!={'type',parameter}:
   raise ValueError('serial_residual requires ar1 with correlation or exponential with rate')
  value=serial[parameter]
  if type(value) not in (int,float) or not math.isfinite(value):
   raise ValueError('serial_residual parameter must be finite numeric')
  controls['serial_residual_type']=kind
  controls['serial_residual_parameter']=format(value,'.17g')
 if 'environment_pair_correlation' in doc:
  value=doc['environment_pair_correlation']
  if (type(value) not in (int,float) or not -1<value<1 or
      doc['relationship']!='pedigree' or 'individual_environment' not in covariance):
   raise ValueError('environment_pair_correlation must lie inside (-1,1) and requires a pedigree and individual_environment')
  controls['environment_pair_correlation']=format(value,'.17g')
 if 'weighted_incidence' in doc:
  incidence=doc['weighted_incidence']
  if not isinstance(incidence,dict) or set(incidence)!={'primary_weight','contributor_weights'}:
   raise ValueError('weighted_incidence requires primary_weight and contributor_weights')
  weights=incidence['contributor_weights']
  if not isinstance(weights,list) or len(weights)!=doc.get('records_per_individual',2):
   raise ValueError('weighted_incidence requires one contributor weight per visit')
  values=[incidence['primary_weight'],*weights]
  if any(type(value) not in (int,float) or not math.isfinite(value) for value in values):
   raise ValueError('incidence weights must be finite numeric')
  controls['incidence_weights']=' '.join(format(value,'.17g') for value in values)
 if 'observation_precision' in doc:
  precision=doc['observation_precision']
  if (not isinstance(precision,dict) or
      set(precision)!={'weight_range','measurement_scale_range','measurement_loadings'}):
   raise ValueError('observation_precision requires weight_range, measurement_scale_range and measurement_loadings')
  for key,extent in (('weight_range',2),('measurement_scale_range',2),('measurement_loadings',len(traits))):
   values=precision[key]
   if (not isinstance(values,list) or len(values)!=extent or
       any(type(value) not in (int,float) or not math.isfinite(value) for value in values)):
    raise ValueError(f'{key} requires {extent} finite numeric values')
   controls[key]=' '.join(format(value,'.17g') for value in values)
  if {'serial_residual','residual_structure'} & set(doc):
   raise ValueError('observation_precision requires independent visits')
 coefficients=1
 if 'regression' in doc:
  regression=doc['regression']
  required={'family','degree','center','scale','periods','environment_scope'}
  if not isinstance(regression,dict) or set(regression)!=required:
   raise ValueError('regression requires family, degree, center, scale, periods and environment_scope')
  if (regression['family'] not in ('power','legendre') or type(regression['degree']) is not int or
      not 1<=regression['degree']<=4 or type(regression['periods']) is not int or
      not 1<=regression['periods']<=doc.get('records_per_individual',2) or
      regression['environment_scope'] not in ('animal','animal_period')):
   raise ValueError('invalid regression family, degree, periods or environment_scope')
  if (any(type(regression[k]) not in (int,float) or not math.isfinite(regression[k]) for k in ('center','scale'))
      or regression['scale']<=0):
   raise ValueError('regression requires finite center and positive scale')
  if 'environment_pair_correlation' in doc:
   raise ValueError('regression does not combine with paired environment')
  coefficients=1+regression['degree']
  for key,value in regression.items():
   controls['regression_'+key]=value if isinstance(value,str) else format(value,'.17g')
 elif 'site_visit' in covariance:
  raise ValueError('site_visit covariance requires regression')
 if 'pedigree_base' in doc:
  base=doc['pedigree_base']
  if (doc['relationship']!='pedigree' or coefficients!=1 or not isinstance(base,dict) or not base or
      set(base)-{'group_mode','group_covariance','group_contrast','gamma'}):
   raise ValueError('pedigree_base requires pedigree with constant trait effects and recognized base settings')
  mode=base.get('group_mode','none')
  if mode not in ('none','fixed','phantom','random'):
   raise ValueError('group_mode must be fixed, phantom or random when supplied')
  if ('group_covariance' in base)!=(mode=='random') or ('group_contrast' in base)!=(mode in ('fixed','phantom')):
   raise ValueError('group settings require group covariance for random groups or a fixed G2 contrast')
  if mode=='none' and 'gamma' not in base:
   raise ValueError('pedigree_base requires groups or gamma')
  controls['base_group_mode']=mode
  for key,dimension in (('gamma',2),('group_covariance',len(traits))):
   if key in base:
    matrix=base[key]
    if (not isinstance(matrix,list) or len(matrix)!=dimension or
        any(not isinstance(row,list) or len(row)!=dimension for row in matrix) or
        any(type(value) not in (int,float) or not math.isfinite(value) for row in matrix for value in row)):
     raise ValueError(f'{key} requires a finite {dimension} by {dimension} covariance')
    controls['base_'+key]=' '.join(format(value,'.17g') for row in matrix for value in row)
  if 'group_contrast' in base:
   values=base['group_contrast']
   if (not isinstance(values,list) or len(values)!=len(traits) or
       any(type(value) not in (int,float) or not math.isfinite(value) for value in values)):
    raise ValueError('group_contrast requires a finite mean per trait')
   controls['base_group_contrast']=' '.join(format(value,'.17g') for value in values)
 if 'spatial' in doc:
  spatial=doc['spatial']
  if (not isinstance(spatial,dict) or set(spatial)!={'rows','columns','trials'} or
      any(type(spatial[key]) is not int or spatial[key]<2 for key in ('rows','columns')) or
      not isinstance(spatial['trials'],list) or not spatial['trials'] or
      len(spatial['trials'])!=doc.get('records_per_individual',2)):
   raise ValueError('spatial requires rows, columns, and one trial specification per visit')
  if (doc['relationship']!='pedigree' or len(traits)!=1 or spatial['rows']*spatial['columns']!=doc.get('herd_size') or
      {'serial_residual','residual_structure','observation_precision','regression'} & set(doc)):
   raise ValueError('spatial requires one trait and a pedigree herd with one animal per plot')
  parameters=('variance','nugget','row_correlation','column_correlation')
  rows=[]
  for trial in spatial['trials']:
   if (not isinstance(trial,dict) or set(trial)!=set(parameters) or
       any(type(value) not in (int,float) or not math.isfinite(value) for value in trial.values())):
    raise ValueError('spatial trial requires finite variance, nugget and row and column correlations')
   rows.extend(trial[key] for key in parameters)
  controls['spatial_rows']=str(spatial['rows'])
  controls['spatial_columns']=str(spatial['columns'])
  controls['spatial_trials']=' '.join(format(value,'.17g') for value in rows)
 if 'external_relationship' in doc:
  if doc['external_relationship'] is not True or doc['relationship']!='pedigree':
   raise ValueError('external_relationship: true exports the simulated pedigree relationship')
  controls['external_relationship']='1'
 if 'grouped_residuals' in doc:
  grouped=doc['grouped_residuals']
  if (not isinstance(grouped,dict) or set(grouped)!={'S1','S2'} or
      {'serial_residual','residual_structure','observation_precision','spatial'} & set(doc)):
   raise ValueError('grouped_residuals requires S1 and S2 covariance blocks and independent visits')
  covariance={**covariance,'residual_S1':grouped['S1'],'residual_S2':grouped['S2']}
 block=doc.get('residual_structure')
 if 'residual_structure' in doc:
  if block!='supplied_blocks' or 'serial_residual' in doc:
   raise ValueError('residual_structure must be supplied_blocks and cannot be combined with serial_residual')
  controls['residual_structure']=block
 for name,matrix in covariance.items():
  q=len(traits)*(coefficients if name in ('genetic','individual_environment') else 1)
  if block=='supplied_blocks' and name=='residual':
   q*=doc.get('records_per_individual',2)
   if not 1<=q<=256:
    raise ValueError('supplied residual block supports up to 256 visit-by-trait coordinates')
  if (not isinstance(matrix,list) or len(matrix)!=q or
      any(not isinstance(row,list) or len(row)!=q for row in matrix)):
   raise ValueError(f'{name} covariance must be a trait-ordered square matrix')
  if any(type(x) not in (int,float) or not math.isfinite(x) for row in matrix for x in row):
   raise ValueError(f'{name} covariance must contain finite values')
  controls[name+'_covariance']=' '.join(format(x,'.17g') for row in matrix for x in row)
 return 'GSIM_MARKER_FREE 1\n'+''.join(key+' '+json.dumps(value)+'\n' for key,value in controls.items())


def crosses_wire(doc):
 fields={'schema','output','trait','pool1','pool2','specific_variance','residual_variance','records_per_cross','seed'}
 if set(doc)-fields or fields-{'output','seed'}-set(doc):
  raise ValueError('invalid cross simulation recipe fields')
 if 'output' in doc and (not isinstance(doc['output'],str) or not doc['output'].strip()):
  raise ValueError('output must be a nonempty directory path')
 trait=doc['trait']
 if not isinstance(trait,str) or not re.fullmatch(r'[A-Za-z0-9_.-]+',trait) or trait=='0':
  raise ValueError('invalid cross response trait')
 controls={'trait':trait}
 for key in ('pool1','pool2'):
  pool=doc[key]
  if (not isinstance(pool,dict) or set(pool)!={'parents','correlation','variance'} or
      type(pool['parents']) is not int or not 2<=pool['parents']<=64):
   raise ValueError('each parent pool requires 2..64 parents, correlation and variance')
  controls[key+'_parents']=str(pool['parents'])
  for item in ('correlation','variance'):
   value=pool[item]
   if type(value) not in (int,float) or not math.isfinite(value):
    raise ValueError('pool correlations and variances must be finite')
   controls[key+'_'+item]=format(value,'.17g')
 for key in ('specific_variance','residual_variance'):
  value=doc[key]
  if type(value) not in (int,float) or not math.isfinite(value) or value<=0:
   raise ValueError('cross variances must be finite and positive')
  controls[key]=format(value,'.17g')
 for key in ('records_per_cross','seed'):
  value=doc.get(key,1)
  if type(value) is not int or not 0<=value<=2**53-3:
   raise ValueError('invalid cross seed or record count')
  controls[key]=str(value)
 return 'GSIM_CROSSES 1\n'+''.join(key+' '+json.dumps(value)+'\n' for key,value in controls.items())


def wire(path):
 path=Path(path).resolve(strict=True);text=path.read_text(encoding='utf-8-sig')
 if any(isinstance(t,(yaml.tokens.AnchorToken,yaml.tokens.AliasToken,yaml.tokens.TagToken)) for t in yaml.scan(text)):raise ValueError('YAML anchors, aliases and tags are unsupported')
 doc=yaml.load(text,Loader=Loader)
 keys={'schema','inputs','traits','seed','genotyped','phenotyped','records_per_individual','visits','missing_rate','residual_covariance','individual_environment_covariance','dominance_covariance','dominance_ridge','maximum_memory_bytes','export_truth_phases','ancestry','serial_residual','output'}
 if isinstance(doc,dict) and doc.get('schema')=='gsim.marker_free/v1':
  return marker_free_wire(doc)
 if isinstance(doc,dict) and doc.get('schema')=='gsim.crosses/v1':
  return crosses_wire(doc)
 if isinstance(doc,dict) and doc.get('schema')=='gsim.gaussian_model/v1':
  if set(doc)-{'schema','inputs','seed','maximum_memory_bytes'} or not isinstance(doc.get('inputs'),dict) or set(doc['inputs'])!={'specification'}:raise ValueError('prepared Gaussian recipe requires inputs.specification and optional seed/memory controls')
  value=doc['inputs']['specification']
  if not isinstance(value,str) or not value:raise ValueError('inputs.specification must be a nonempty path')
  spec=(path.parent/value).resolve(strict=True)
  if not spec.is_file():raise ValueError('inputs.specification must be a regular file')
  out='GSIM_GAUSSIAN 1\nspecification '+json.dumps(spec.as_posix(),ensure_ascii=False)+'\n'
  for key in ('seed','maximum_memory_bytes'):
   if key in doc:
    value=doc[key]
    if isinstance(value,bool) or not isinstance(value,int) or not 0<=value<=2**53-3:raise ValueError('invalid Gaussian integer control: '+key)
    out+=key+' '+json.dumps(str(value))+'\n'
  return out
 if not isinstance(doc,dict) or set(doc)-keys or doc.get('schema')!='gsim.simulation/v1':raise ValueError('invalid simulation schema or unknown keys')
 if 'output' in doc and (not isinstance(doc['output'],str) or not doc['output'].strip()):
  raise ValueError('output must be a nonempty directory path')
 if 'records_per_individual' in doc and 'visits' in doc:raise ValueError('specify records_per_individual or legacy visits, not both')
 inputs=doc.get('inputs');traits=doc.get('traits')
 phased='ancestry' in doc
 effect_input='founder_ancestries' if phased else 'effects'
 if not isinstance(inputs,dict) or set(inputs)!={'pedigree','variants','founders',effect_input}:
  raise ValueError(f'inputs must name pedigree, variants, founders and {effect_input}')
 if not isinstance(traits,list) or not traits or any(not isinstance(t,str) for t in traits):raise ValueError('traits must be a nonempty string list')
 if any(not re.fullmatch(r'[A-Za-z0-9_.-]+',t) or t=='0' for t in traits):raise ValueError('invalid trait identity')
 c={}
 for k,v in inputs.items():
  if not isinstance(v,str) or not v:raise ValueError('input paths must be nonempty strings')
  p=(path.parent/v).resolve(strict=True)
  if not p.is_file():raise ValueError('input must be a regular file')
  c[k]=p.as_posix()
 if 'export_truth_phases' in doc:
  if not isinstance(doc['export_truth_phases'],bool):raise ValueError('export_truth_phases must be boolean')
  c['export_truth_phases']='1' if doc['export_truth_phases'] else '0'
 c['traits']=' '.join(traits)
 for k in ('seed','genotyped','phenotyped','records_per_individual','visits','maximum_memory_bytes'):
  if k in doc:
   v=doc[k]
   if isinstance(v,bool) or not isinstance(v,int):raise ValueError(k+' must be an integer')
   c[k]=str(v)
 if 'missing_rate' in doc:
  v=doc['missing_rate']
  if isinstance(v,bool) or not isinstance(v,(int,float)) or not math.isfinite(v):raise ValueError('missing_rate must be finite numeric')
  c['missing_rate']=format(v,'.17g')
 if 'serial_residual' in doc:
  serial=doc['serial_residual']
  kind=serial.get('type') if isinstance(serial,dict) else None
  parameter={'ar1':'correlation','exponential':'rate'}.get(kind) if isinstance(kind,str) else None
  if parameter is None or not {'type',parameter} <= set(serial) <= {'type',parameter,'positions'}:
   raise ValueError('serial_residual requires AR1 correlation or exponential rate and optional positions')
  value=serial[parameter]
  if type(value) not in (int,float) or not math.isfinite(value):
   raise ValueError('serial residual parameter must be finite numeric')
  c['serial_residual_type']=kind
  c['serial_residual_parameter']=format(value,'.17g')
  if 'positions' in serial:
   positions=serial['positions']
   if not isinstance(positions,list) or any(type(x) not in (int,float) or not math.isfinite(x) for x in positions):
    raise ValueError('serial positions must be a list of finite numbers')
   c['serial_residual_positions']=' '.join(format(value,'.17g') for value in positions)
 q=len(traits)
 def covariance_entries(matrix,width,name):
  if not isinstance(matrix,list) or len(matrix)!=width or any(not isinstance(row,list) or len(row)!=width for row in matrix):
   raise ValueError(name+' must be a square matrix in the declared order')
  if any(type(x) not in (int,float) or not math.isfinite(x) for row in matrix for x in row):
   raise ValueError(name+' must be finite numeric')
  return ' '.join(format(x,'.17g') for row in matrix for x in row)
 if phased:
  ancestry=doc['ancestry']
  if not isinstance(ancestry,dict) or not {'labels','snp_covariance'} <= set(ancestry) <= {'labels','snp_covariance','lap'}:
   raise ValueError('ancestry requires labels and snp_covariance, with optional lap')
  labels=ancestry['labels']
  if (not isinstance(labels,list) or not 2<=len(labels)<=255 or
      any(not isinstance(b,str) or not re.fullmatch(r'[A-Za-z0-9_.-]+',b) or b=='0' for b in labels) or
      len(set(labels))!=len(labels)):
   raise ValueError('ancestry labels must be 2..255 distinct nonzero identifiers')
  c['ancestry_labels']=' '.join(labels)
  c['ancestry_snp_covariance']=covariance_entries(ancestry['snp_covariance'],len(labels)*q,'ancestry.snp_covariance')
  if 'lap' in ancestry:
   lap=ancestry['lap']
   if not isinstance(lap,dict) or set(lap)!={'reference_ancestry','covariance'} or lap['reference_ancestry'] not in labels:
    raise ValueError('ancestry.lap requires a declared reference_ancestry and covariance')
   c['ancestry_reference']=lap['reference_ancestry']
   c['ancestry_lap_covariance']=covariance_entries(lap['covariance'],(len(labels)-1)*q,'ancestry.lap.covariance')
 if 'dominance_ridge' in doc:
  ridge=doc['dominance_ridge']
  if isinstance(ridge,bool) or not isinstance(ridge,(int,float)) or not math.isfinite(ridge) or ridge<0:
   raise ValueError('dominance_ridge must be finite and nonnegative')
  c['dominance_ridge']=format(ridge,'.17g')
 for key in ('residual_covariance','individual_environment_covariance','dominance_covariance'):
  if key not in doc:continue
  c[key]=covariance_entries(doc[key],q,key)
 return 'GSIM_SIMULATION 1\n'+''.join(k+' '+json.dumps(v,ensure_ascii=False)+'\n' for k,v in c.items())
def main():
 p=argparse.ArgumentParser(prog='gsim');cmd=p.add_subparsers(dest='command',required=True);x=cmd.add_parser('simulate');x.add_argument('recipe',type=Path);x.add_argument('--output',type=Path);x.add_argument('--exe',type=Path);x.add_argument('--model-driver',type=Path);x.add_argument('--model-preparer',type=Path)
 a=p.parse_args();started=time.perf_counter()
 document=yaml.load(a.recipe.read_text(encoding='utf-8-sig'),Loader=Loader)
 if isinstance(document,dict) and document.get('schema')=='gsim.marker_model/v1':
  from marker_model import simulate
  simulate(Path(__file__).resolve(),a.recipe,document,a.output,a.exe)
  target=a.output.resolve() if a.output is not None else (a.recipe.resolve().parent/document['output']).resolve()
  print(json.dumps(dict(accepted=True,output=str(target),simulation_seconds=time.perf_counter()-started)))
  return
 full_gaussian=isinstance(document,dict) and document.get('schema')=='gsim.gaussian_model/v1' and 'model' in document
 recipe=None if full_gaussian else wire(a.recipe)
 exe=a.exe
 if exe is None:
  for suffix in ('','.exe'):
   candidate=Path(__file__).resolve().parents[2]/'bin'/('gsim_native'+suffix)
   if candidate.is_file():exe=candidate;break
 if exe is None:raise ValueError('gsim_native not installed; supply --exe or install the standalone build')
 if a.output is None:
  declared = document.get('output') if isinstance(document,dict) else None
  if not full_gaussian and (not isinstance(document,dict) or document.get('schema') not in ('gsim.simulation/v1','gsim.marker_free/v1','gsim.crosses/v1')):
   p.error('--output is required for this simulation schema')
  if not isinstance(declared,str) or not declared.strip():
   p.error('--output is required unless the recipe declares a nonempty output directory')
  target=(a.recipe.resolve(strict=True).parent/declared).resolve()
 else:
  target=a.output.resolve()
 if target.exists():raise ValueError('preserve existing simulation output')
 if full_gaussian:
  allowed={'schema','model','design_inputs','seed','maximum_memory_bytes','maximum_dimension','output'}
  if 'output' in document and (not isinstance(document['output'],str) or not document['output'].strip()):
   raise ValueError('output must be a nonempty directory path')
  text=a.recipe.read_text(encoding='utf-8-sig')
  if any(isinstance(t,(yaml.tokens.AnchorToken,yaml.tokens.AliasToken,yaml.tokens.TagToken)) for t in yaml.scan(text)):raise ValueError('YAML anchors, aliases and tags are unsupported')
  if set(document)-allowed or not isinstance(document.get('model'),str) or not isinstance(document.get('design_inputs'),dict) or not document['design_inputs']:raise ValueError('invalid Gaussian model simulation recipe')
  for key in ('seed','maximum_memory_bytes','maximum_dimension'):
   if key in document and (isinstance(document[key],bool) or not isinstance(document[key],int) or not 0<=document[key]<=2**53-3):raise ValueError('invalid Gaussian integer control: '+key)
  root=Path(__file__).resolve().parents[2];preparer=a.model_preparer or root/'share/gsuite/model_simulation.py'
  driver=a.model_driver
  if driver is None:
   for suffix in ('','.exe'):
    candidate=root/'bin'/('gsuite_model_driver'+suffix)
    if candidate.is_file():driver=candidate;break
  if not preparer.is_file() or driver is None:raise ValueError('Gaussian model generation requires matching gsuite preparation and native driver; install the matched bundle or supply --model-preparer and --model-driver')
  base=a.recipe.resolve(strict=True).parent;model=(base/document['model']).resolve(strict=True)
  design=[]
  for key,value in document['design_inputs'].items():
   if not isinstance(key,str) or not isinstance(value,str) or not value:raise ValueError('invalid Gaussian design input')
   design+=['--design-input',key+'='+str((base/value).resolve(strict=True))]
  prepared=target.with_name(target.name+'.preparation')
  args=[sys.executable,str(preparer),'prepare','--model',str(model),*design,'--output',str(prepared),'--exe',str(driver)]
  if 'maximum_dimension' in document:args+=['--maximum-dimension',str(document['maximum_dimension'])]
  subprocess.run(args,check=True)
  recipe='GSIM_GAUSSIAN 1\nspecification '+json.dumps((prepared/'specification.txt').as_posix(),ensure_ascii=False)+'\n'
  for key in ('seed','maximum_memory_bytes'):
   if key in document:recipe+=key+' '+json.dumps(str(document[key]))+'\n'
 with tempfile.TemporaryDirectory(prefix='gsim-recipe-') as temp:
  config=Path(temp)/'recipe.txt';config.write_text(recipe,encoding='utf8',newline='\n')
  subprocess.run([str(exe.resolve(strict=True)),'--wire',str(config),str(target)],check=True)
 if full_gaussian:subprocess.run([sys.executable,str(preparer),'collect','--model',str(model),*design,'--prepared',str(prepared),'--output',str(target)],check=True)
 print(json.dumps(dict(accepted=True,output=str(target),simulation_seconds=time.perf_counter()-started)))
if __name__=='__main__':
 try:main()
 except (ValueError,OSError,subprocess.CalledProcessError,yaml.YAMLError) as e:raise SystemExit('gsim: '+str(e))
