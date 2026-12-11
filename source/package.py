# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Freeze the source-bound native cervical plate and verified selection."""
import json
import os
from pathlib import Path
import struct
import subprocess
import sys

import author as a

n=a.native
n.HERE=a.HERE
n.SLUG=a.SLUG
n.ASSET=a.ASSET
n.PRODUCER=a.PRODUCER
C=a.HERE/'canonical'
FIELDS=a.whole_folder()
BUNDLE=C/(a.SLUG+'.hmc')
STRUCT=C/(a.SLUG+'.q42')
FMA='http://purl.org/sig/ont/fma/fma'
UB='http://purl.obolibrary.org/obo/UBERON_'
VAT=Path('C:/github/ontology/biomedical')
REFERENCES={
 'C1 lateral mass and atlas ring':'https://pubmed.ncbi.nlm.nih.gov/12954539/',
 'Subaxial three-dimensional anatomy':'https://pubmed.ncbi.nlm.nih.gov/1948369/',
 'Cervical uncinate processes and transverse foramina':'https://pubmed.ncbi.nlm.nih.gov/26778467/',
 'Lower cervical transverse foramen variation':'https://pubmed.ncbi.nlm.nih.gov/31911157/',
 'Variation in vertebral artery entry levels':'https://pubmed.ncbi.nlm.nih.gov/30192360/',
}


def save(name,value):
    n.save(C/name,value)


def write(name,value):
    (C/name).write_text(value,encoding='utf-8')


def semantics(sections, freeze=True):
    e='http://www.w3.org/2000/01/rdf-schema#label'
    terms=[(FMA+str(x),VAT/'FMA/fma.q42') for x in [*range(12519,12526),24043,75068,9680]]
    terms.extend([(UB+str(x),VAT/'uberon/uberon.q42') for x in ['0000130','0006692']])
    prior=a.HERE/'semantic-trial-88deg/ontology-readback.json'
    if prior.exists():
        vocab=json.loads(prior.read_bytes())
        assert all(vocab[iri]['labels'] for iri,_ in terms)
    else:
        vocab={}
        for iri,vault in terms:
            rows=n.sparql(vault,f'SELECT ?label WHERE {{ <{iri}> <{e}> ?label }}',C/(iri.rsplit('/',1)[-1]+'-identity.log'),16)
            assert rows,iri
            vocab[iri]={'vault':a.pin(vault),'labels':[row['?label'] for row in rows]}
    save('ontology-readback.json',vocab)
    if not freeze:
        return
    p='@prefix a: <urn:qualia:anatomy:atlas:> .\n@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .\n'
    lines=[a.NOTICE,p,f'<{a.ASSET}> a a:TeachingBoneAssembly ; rdfs:label "C1–C7 articulated cervical column" .']
    for k,iri in enumerate(a.LEVELS,1):
        lines.append(f'<{a.ASSET}> a:hasLevel <{iri}> .')
        lines.append(f'<{iri}> a a:CervicalVertebra ; a:anatomicalReference <{FMA}{12518+k}> ; rdfs:label "C{k}" .')
    lines.extend([
        f'<{a.LEVELS[1]}> a:hasPart <{a.ASSET}#dens> .',
        f'<{a.ASSET}#dens> a:anatomicalReference <{FMA}24043> .',
        f'<{a.CAVITIES["central"]}> a a:OsseousOpening ; a:anatomicalReference <{FMA}9680>, <{UB}0006692> ; rdfs:label "Cervical vertebral canal" .',
        f'<{a.CAVITIES["transverse"]}> a a:OsseousOpening ; a:anatomicalReference <{UB}0000130> ; rdfs:label "Bilateral cervical transverse foraminal conduits" .',
    ])
    for iri in a.LEVELS[2:6]:
        lines.append(f'<{iri}> a:hasPart <{iri}-left-uncinate>, <{iri}-right-uncinate> .')
        for side in ('left','right'):
            lines.append(f'<{iri}-{side}-uncinate> a:anatomicalReference <{FMA}75068> .')
    for k,item in sections.items():
        rows=[f'<{a.ASSET}> a:hasSection <{a.ASSET}#{item["selected"]}> .',
              f'<{a.ASSET}#{item["selected"]}> a:sectionOf <{item["lumenIri"]}> ; rdfs:label {json.dumps(item["selected"])} .']
        lines.extend(rows)
    for title,url in REFERENCES.items():
        lines.append(f'<{a.ASSET}> a:evidence <{url}> .\n<{url}> rdfs:label {json.dumps(title)} .')
    write('element.n3','\n'.join(lines)+'\n')
    write(a.SLUG+'.n3','\n'.join(lines)+'\n'+f'<{a.ASSET}> a:openScope {json.dumps(a.OPEN_SCOPE)} .\n')
    write('element.shacl.ttl',a.NOTICE+'\n'+p+'@prefix sh: <http://www.w3.org/ns/shacl#> .\n'+
          'a:OpeningShape a sh:NodeShape ; sh:targetClass a:OsseousOpening ; sh:nodeKind sh:IRI .\n')
    write('element.shex',a.NOTICE+'\nPREFIX a: <urn:qualia:anatomy:atlas:>\n<Opening> { a:anatomicalReference IRI + }\n')
    write('partonomy-rules.n3',a.NOTICE+'\n'+p+'{ ?assembly a:hasLevel ?level . ?level a:hasPart ?part . } => { ?assembly a:hasPart ?part . } .\n')
    write('authorship.n3',a.NOTICE+'\n'+p+f'<{a.ASSET}> a:creator "Timothy Charles Holborn" ; a:license <https://creativecommons.org/licenses/by-nc-nd/4.0/> .\n')
    strata=['Continuum and Field Mechanics','Rigid Multibody Kinetics','Soft Body and Fluid Continuum','Molecular and Chemical Kinetics','Cellular and Tissue Morphogenesis','Ecological and Geomorphic Context','L6QuantumPhysics']
    write('manifest.q42.yaml',a.NOTICE+'\nschema: yaml-ld-q42\nversion: 2\nentity_iri: '+json.dumps(a.ASSET)+'\nstrata:\n'+''.join(
        f'  L{i}: {{ label: {json.dumps(label)}, scope: {json.dumps("osseous teaching geometry" if i==0 else "SKL2 articulation" if i==1 else "not modeled")} }}\n' for i,label in enumerate(strata)))
    for src,dest in [(C/'element.n3',C/'element.q42'),(C/(a.SLUG+'.n3'),STRUCT)]:
        if dest.exists():
            continue
        n.native(['compile','--source',src,'--out',dest,'--format','n3'],C/(dest.stem+'-compile.log'))
    parity={}
    for vault in (C/'element.q42',STRUCT):
        levels=n.sparql(vault,f'SELECT ?level WHERE {{ <{a.ASSET}> <urn:qualia:anatomy:atlas:hasLevel> ?level }}',C/(vault.stem+'-levels.log'),16)
        openings=n.sparql(vault,'SELECT ?iri WHERE { ?iri <http://www.w3.org/1999/02/22-rdf-syntax-ns#type> <urn:qualia:anatomy:atlas:OsseousOpening> }',C/(vault.stem+'-openings.log'),16)
        assert {x['?level'].strip('<>') for x in levels}==set(a.LEVELS),levels
        assert {x['?iri'].strip('<>') for x in openings}==set(a.CAVITIES.values()),openings
        parity[vault.name]=dict(vault=a.pin(vault),levels=levels,openings=openings)
    save('semantic-parity.json',parity)
    write('species.md',f'# Cervical column\n\n{a.SCOPE}\n\n{a.OPEN_SCOPE}\n\n## Sources\n\n'+''.join(f'- [{k}]({v})\n' for k,v in REFERENCES.items()))


def sections_from_leaf(path):
    data=path.read_bytes()
    at,count=struct.unpack_from('<II',data,56)
    result={}
    for i in range(count):
        record=at+i*24
        start,length=struct.unpack_from('<II',data,record+4)
        result[data[record]]=data[start:start+length]
    return result


def verify():
    leaf=C/'export'/(a.SLUG+'.10d')
    metrics=n.inspect_leaf(leaf)
    for k in ['hasSkl2','hasHolo','hasSdfb','hasCbld']:
        assert metrics[k],(k,metrics)
    for k in ['boundaryEdges','nonmanifoldEdges','unbalancedEdges','degenerateFaces']:
        assert metrics[k]==0,(k,metrics[k])
    assert len(metrics['shells'])==7,metrics['shells']
    replay=n.reopen_overlay(C)
    assert n.sha(replay)==n.sha(BUNDLE)
    n.preview_overlay(C)
    report=n.verify_overlay(C)
    parity=n.verify_hmc_members(BUNDLE,C/'export',[a.SLUG+'.10d',a.SLUG+'.sdfb',a.SLUG+'.q42','element.q42'])
    leaf_sections=sections_from_leaf(leaf)
    assert leaf_sections[24]==(C/'export'/(a.SLUG+'.sdfb')).read_bytes()
    sk=leaf_sections[16]
    magic,version,_,joint_count=struct.unpack_from('<4sHHH',sk)
    assert (magic,version,joint_count)==(b'SKL2',2,10)
    joints={}
    for iri,parent in [(a.ASSET,65535),*[(iri,i) for i,iri in enumerate(a.LEVELS[::-1])],*[(iri,0) for iri in a.CAV_IRIS]]:
        h=0xcbf29ce484222325
        for byte in iri.encode('utf-8'):
            h=((h^byte)*0x100000001b3)&0xffffffffffffffff
        key=(h&0x0fffffffffffffff).to_bytes(8,'little')
        position=sk.index(key,32)
        assert sk.find(key,position+8)<0 and iri.encode('utf-8') in leaf_sections[8]
        assert struct.unpack_from('<H',sk,position+8)[0]==parent
        joints[iri]=dict(parent=parent,fingerprint=key[::-1].hex())
    save('native-verification.json',dict(verified=report,bundleMemberParity=parity,nativeLeaf=metrics,strict=a.pin(replay),
                                        embeddedAndExternalFieldMatch=True,nativeJoints=joints))
    validate_model(leaf)


def validate_model(leaf):
    points,_=n.decode_geometry(leaf)
    extent=max(p[1] for p in points)-min(p[1] for p in points)
    fields=[{'name':name,'value':value,'claim_basis':basis} for name,value,basis in [
        ('height_or_length_m',extent,'Derived'),('body_mass_kg',None,'Unknown'),('cortical_bmd_g_cm3',None,'Unknown'),
        ('kinematic_solver_regime','SKL2 hierarchy and rigid bone pose fixture','ModelAssumption'),
        ('joint_swing_twist_limits',[.48,.48,-.48,.48],'ModelAssumption'),('musculotendon_actuation_pathways',None,'Unknown'),
        ('multiscale_strata_l0_l6',['L0','L1','L2','L3','L4','L5','L6QuantumPhysics'],'Derived')]]
    args=dict(subject_class='HumanAnatomy',asset_10d_path=str(leaf),fields=fields,
        data_ttl=(C/'element.n3').read_text(encoding='utf-8'),shapes_ttl=(C/'element.shacl.ttl').read_text(encoding='utf-8'))
    requests=[{'jsonrpc':'2.0','id':1,'method':'initialize','params':{'protocolVersion':'2025-03-26',
        'capabilities':{},'clientInfo':{'name':a.PRODUCER,'version':'1'}}},
        {'jsonrpc':'2.0','method':'notifications/initialized'},
        {'jsonrpc':'2.0','id':2,'method':'tools/call','params':{'name':'synth_validate_model','arguments':args}}]
    response=subprocess.run([str(n.SYNTH),'mcp'],cwd=a.HERE,env=dict(os.environ,SYNTH_INPUT_ROOT='C:/github',
        SYNTH_OUTPUT_ROOT=str(a.HERE)),check=True,encoding='utf-8',capture_output=True,timeout=180,
        input='\n'.join(map(json.dumps,requests))+'\n')
    item=next(x['result'] for x in map(json.loads,response.stdout.splitlines()) if x.get('id')==2)
    report=item.get('structuredContent') or json.loads(item['content'][0]['text'])
    assert report['status']=='pass' and report['shacl_extension_validation']['conforms'],report
    save('model-validation.json',{'result':report,'fields':fields})


def bundle():
    C.mkdir(exist_ok=True)
    sections=a.choose_sections()
    save('native-section-matrix.json',sections)
    semantics(sections)
    run=a.run_path()
    bindings={}

    def add(key,kind,path):
        assert path.is_file(),path
        bindings[key]=(f'bound-{len(bindings)}',kind,path)

    for kind in ('10d','sdfb'):
        p=FIELDS/(a.SLUG+'.'+kind)
        add(p.name,kind,p)
    add('registered/whole-section-source.10d','10d',a.cut_inputs('whole'))
    for scope in ('atlas','sagittal','coronal'):
        source=a.cut_inputs(scope)
        add('registered/'+source.name,'10d',source)
        for p in source.parent.glob('*.sdfb'):
            add('registered/'+p.name,'sdfb',p)
        add('authoring/'+scope+'.vibe','vibe',source.parent.parent/'source.vibe')
    cuts=run/'sections-native'
    for p in (cuts/'export/sections').glob('*.json'):
        add('sections/'+p.name,'json',p)
    geometry=[p for p in sorted((run/'geometry').glob('*.json')) if p.name!='exact-native-face-data.json']
    for p in [run/'signed-physical-routes.json',*geometry,run/'motion/lordosis-rotation-and-landmarks.json',
              run/'motion/subaxial-pitch-execution.json']:
        add('verification/'+p.name,'json',p)
    add('diagnostics/exact-native-r56.sdf','sdf',run/'geometry/exact-native-r56.sdf')
    add('authoring/field_controls.py','text',a.HERE/'field_controls.py')
    add('authoring/sample-field.cjs','text',a.HERE/'sample-field.cjs')
    add('authoring/lower_pose.py','text',a.HERE/'lower_pose.py')
    if os.environ.get('W73_WHOLE_SAMPLE_MESH'):
        add('verification/compaction.json','json',run/'sampling-compact/compaction.json')
        add('registered/compact-field-scaffold.10d','10d',Path(os.environ['W73_WHOLE_SAMPLE_MESH']))
        add('authoring/compact.py','text',a.HERE/'compact.py')
    for kind,p in [('vibe',cuts/'source.vibe'),('vibe',FIELDS.parent/'source.vibe'),('text',a.HERE/'author.py'),('text',Path(__file__))]:
        add('authoring/'+p.parent.name+'-'+p.name,kind,p)
    p=run/'motion/native/cervical-rotation-five-degrees-archetype.10d'
    add('motion/'+p.name,'10d',p)
    p=run/'motion/pitch-native/cervical-c4-pitch-one-degree-archetype.10d'
    add('motion/'+p.name,'10d',p)
    for i,p in enumerate(a.SOURCES,1):
        add(f'historical/c{i}.10d.source','binary',p)
    for filename,kind in [('element.n3','n3'),(a.SLUG+'.n3','n3'),('element.shacl.ttl','ttl'),('element.shex','text'),
        ('partonomy-rules.n3','n3'),('authorship.n3','n3'),('manifest.q42.yaml','yaml'),('species.md','text'),
        ('semantic-parity.json','json'),('ontology-readback.json','json'),('native-section-matrix.json','json'),
        ('element.q42','q42'),(a.SLUG+'.q42','q42')]:
        add(filename,kind,C/filename)
    files=','.join(f'{{key:"{member}",input:"{key}",kind:"{kind}"}}' for member,(key,kind,_) in bindings.items())
    n.execute_vibe(C,a.NOTICE.replace('# ','// ')+f'let mut asset = {{files:[{files}]}};\n',BUNDLE.name,bindings.values())
    verify()


def handoff():
    sections=json.loads((C/'native-section-matrix.json').read_bytes())
    report=json.loads((C/'native-verification.json').read_bytes())
    export=C/'export'
    files=dict(leaf=export/(a.SLUG+'.10d'),field=export/(a.SLUG+'.sdfb'),bundle=BUNDLE,
               elementVault=export/'element.q42',structureVault=export/(a.SLUG+'.q42'))
    preview={k:a.pin(C/'preview'/f'{v}-view-assumed.png') for k,v in [('front','front'),('side','side'),('threeQuarter','three-quarter')]}
    reviews=[C/'native-verification.json',C/'native-section-matrix.json',C/'model-validation.json',export/'verification/signed-physical-routes.json',
             export/'verification/lordosis-rotation-and-landmarks.json',export/'verification/physical-intersections.json',
             export/'verification/axial-levels.json',export/'verification/subaxial-pitch-execution.json']
    strict=C/'strict'/BUNDLE.name
    assert n.sha(BUNDLE)==n.sha(strict)
    selection=a.HERE/'selection.json'
    n.save(selection,dict(job=a.JOB,assetId=a.ASSET,producer=a.PRODUCER,scope=a.SCOPE,openScope=a.OPEN_SCOPE,mode='repaired',
           packageRoot=a.HERE.as_posix(),files={k:a.pin(v) for k,v in files.items()},threeViews=preview,strictHmc=a.pin(strict),
           reviewEvidence=[a.pin(p) for p in reviews]))
    artifacts={selection,a.HERE/'author.py',a.HERE/'package.py',strict,*files.values(),*reviews,*(Path(x['path']) for x in preview.values())}
    artifacts.update(p for p in C.rglob('*') if p.is_file() and 'strict' not in p.relative_to(C).parts and p.suffix!='.lock')
    n.save(a.HERE/'producer-handoff.json',dict(schema='qualia.anatomy.producer-handoff/v1',wave=73,job=a.JOB,assetId=a.ASSET,
       producer=a.PRODUCER,candidateRun='canonical',packageRoot=a.HERE.as_posix(),scope=a.SCOPE,openScope=a.OPEN_SCOPE,
       candidateMember='outputs/'+a.SLUG+'.10d',hmc=a.pin(BUNDLE),nativeLeaf=a.pin(files['leaf']),strictHmc=a.pin(strict),selection=a.pin(selection),
       reopenMatch=True,sections=sections,meshTriangleCount=report['nativeLeaf']['meshTriangles'],artifacts=[a.pin(p) for p in sorted(artifacts)],
       producerVisualReview='Reviewed native front, side and three-quarter views and separate registered anatomical section controls.'))


if __name__=='__main__':
    {'bundle':bundle,'verify':verify,'handoff':handoff}[sys.argv[1]]()
