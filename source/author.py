# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Wave 73 cervical assembly. Native workflow adapted from the Wave 59 A / Wave 70 descendants."""
from collections import Counter, defaultdict, deque
from itertools import product
import importlib.util
import json
import math
import os
from pathlib import Path
import struct
import sys

HERE=Path(__file__).resolve().parent
PROD=HERE.parent.parent
ATLAS=Path("C:/github/anatomy/working/medical-atlas")
def load(name,path):
    s=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(s)
    s.loader.exec_module(module)
    return module

native=load("gold_native",PROD/"anatomy-wave68/rt-actions-vibescript-r2/author.py")
surface=load("cervical_geometry_reference",PROD/"anatomy-wave67/found-field-topology-r2/author.py")
native.HERE=HERE
ASSET="urn:qualia:anatomy:medical-atlas:cervical:adult-reference:female-c1-to-c7-articulated-cervical-column-atlas-axis-dens-uncinate-and-bilateral-transverse-foramina-skl2:r2"
SLUG=ASSET.split(":")[-2]
PRODUCER="w73-p1-ax-cervical-c1-c7-column"
JOB="AX-CERVICAL"
CAVITIES={
    "central":ASSET+"#cervical-c1-c7-vertebral-canal-lumen",
    "transverse":ASSET+"#cervical-bilateral-transverse-foraminal-conduit-lumen",
}
WALL=ASSET+"#cervical-cortical-wall"
NEUTRAL=ASSET+"#unassigned-geometric-aperture"
NOTICE=native.NOTICE
RUN=os.environ.get("W73_CERVICAL_ATTEMPT","attempt-a")
POSE=[
    (0.,0.,0.,0.),(0.,-18.,0.,0.),(0.,-39.,1.,0.),(0.,-58.,3.1,0.),
    (0.,-79.,2.8,0.),(0.,-101.,.8,0.),(0.,-126.,-2.7,0.),
]
SOURCES=[ATLAS/f"production-wave-07/cervical/c{i}/members/c{i}.10d" for i in range(1,8)]
C7_PRIOR=ATLAS/"production-wave-69/evidence/receipts/AX-CERVICAL/coordinator.json"
SCOPE=("Complete C1–C7 procedural female-reference bony teaching column in a common metric lordotic pose. "
       "Includes an atlas ring, axis dens, lower cervical posterior and uncinate morphology, central vertebral canal and paired osseous transverse holes.")
OPEN_SCOPE=("Osseous routes and interlevel exits are open to surrounding space. Their aperture geometry carries no assumed continuity of a vessel wall, nerves, discs, perfusion or physiologic motion. "
            "The C7 holes have no claim of usual vertebral-artery transmission. Individual donor correspondence, cartilage contact, soft tissues and clinical or visitor release are open.")

def pin(path):
    return native.pin(path)

def run_path():
    return HERE/RUN

def convert(src,dest,scope):
    if dest.exists():
        return
    native.native(["convert-3d","--source",src,"--out",dest,"--license","CC-BY-NC-ND-4.0",
      "--creator","Timothy Charles Holborn","--uri",ASSET+"#"+scope,
      "--attribution",native.COPYRIGHT+"; original native cervical authoring, common-frame registration; "+native.LICENSE_URI],
      src.with_suffix(".conversion.log"))

def level_frame(points,index):
    x0,y0,z0,theta=POSE[index]
    c,s=math.cos(theta),math.sin(theta)
    return [(x+0.001*x0,c*y-s*z+0.001*y0,s*y+c*z+0.001*z0) for x,y,z in points]

def geometry():
    out=run_path()/"geometry"
    out.mkdir(parents=True,exist_ok=True)
    obj=out/"cervical-column.obj"
    placements=[]
    all_geometry=[]
    for n,path in enumerate(SOURCES):
        points,faces=native.decode_geometry(path)
        metric=[tuple(.01*v for v in p) for p in points]
        transformed=level_frame(metric,n)
        placements.append({"level":n+1,"source":pin(path),
            "centimetreToMetre":.01,"translationMm":POSE[n][:3],"pitchRad":POSE[n][3],
            "triangles":len(faces),"vertices":len(points),
            "boundsMm":[[1000*f(p[a] for p in transformed) for a in range(3)] for f in (min,max)]})
        all_geometry.append((transformed,faces))
    if not obj.exists():
        with obj.open("x",encoding="utf-8",newline="\n") as stream:
            stream.write(NOTICE)
            offset=1
            for i,(points,faces) in enumerate(all_geometry,1):
                stream.write(f"o C{i}\n")
                for p in points:
                    stream.write("v "+" ".join(f"{x:.11g}" for x in p)+"\n")
                for tri in faces:
                    stream.write("f "+" ".join(str(x+offset) for x in tri)+"\n")
                offset+=len(points)
    convert(obj,out/"native","cervical-registered-source")
    raw=out/"native/cervical-column-archetype.10d"
    native.save(out/"registration.json",dict(levels=placements,frame="+X left, +Y superior, +Z anterior",chartUnit="metre",
        rawRegisteredNative=pin(raw),scope="Procedural metric registration of the exact historic authored bone signatures. No donor identity or scan-to-scan articulation.",
        replacedHistoricalRepresentative=pin(C7_PRIOR)))
    print(raw,flush=True)
    return raw

def source_primary():
    return run_path()/"geometry/native/cervical-column-archetype.10d"

def actual_mesh_probe():
    path=source_primary()
    points,faces=native.decode_geometry(path)
    m=native.inspect_leaf(path)
    assert len(m["shells"])==7 and not any(m[k] for k in ("nonmanifoldEdges","boundaryEdges","unbalancedEdges","degenerateFaces")),m
    assert all(sh["signedSixVolumeQuantized"]>0 for sh in m["shells"]),m
    crossings=native.intersection_screen((points,faces))
    native.save(run_path()/"geometry/physical-intersections.json",dict(nativeSource=pin(path),counts=m,triangles=crossings))
    assert not crossings["properNonAdjacentCrossings"],crossings
    outlines=[]
    for i,(_,y,_) in enumerate(p[:3] for p in POSE):
        plane=[0,1,0,-.001*y]
        c=surface.cut_contours(surface.mesh_surface(path),plane)
        loops=sorted((p for p in c["cavities"] if p["areaMm2"]>5),key=lambda r:r["centroidM"][0])
        assert len(loops)==3 and not c["openVertices"],(i+1,c["openVertices"],loops)
        outlines.append(dict(level=i+1,plane=plane,apertures=dict(zip(("right","central","left"),loops))))
    native.save(run_path()/"geometry/axial-levels.json",dict(rows=outlines,nativeSource=pin(path)))
    print("Closed seven shells, no crossings, all levels with three exact openings",flush=True)

if __name__=="__main__" and sys.argv[1:2]==["geometry"]:
    geometry()
    actual_mesh_probe()

LEVELS=[ASSET+f"#c{i}" for i in range(1,8)]
CAV_IRIS=list(CAVITIES.values())
def rig_joints():
    # Lower support root, then superiorly ordered segment actuators.
    rt=[f'{{iri:"{ASSET}",swing_twist_rad:[0,0,0,0]}}']
    for j,n in enumerate(range(7,0,-1)):
        a=.48 if n==1 else .18 if n==2 else .12
        length=abs(POSE[n-1][1]-POSE[n][1])*.001 if n!=7 else .020
        rt.append(f'{{iri:"{LEVELS[n-1]}",parent:{j},bone_length_m:{length:.6f},swing_twist_rad:[{a},{a},-{a},{a}],epistemic_tier:6,observation_method:0,confidence_q8:155}}')
    for iri in CAV_IRIS:
        rt.append(f'{{iri:"{iri}",parent:0,bone_length_m:0.01,swing_twist_rad:[0,0,0,0]}}')
    return "["+",".join(rt)+"]"

def whole_native():
    root=run_path()/os.environ.get('W73_WHOLE_FIELD_FOLDER','whole-fields')
    sample_res=int(os.environ.get('W73_WHOLE_RES','56'))
    bake_source=os.environ.get('W73_WHOLE_SAMPLE_MESH')
    dense=os.environ.get('W73_EXACT_DENSE')
    r=[NOTICE.replace("# ","// "), 'requires [capability("capability.invoke")];']
    rings=[[[-.004,0,-.004],[.004,0,-.004],[.004,0,.004],[-.004,0,.004]],
           [[-.004,.005,-.004],[.004,.005,-.004],[.004,.005,.004],[-.004,.005,.004]]]
    r.extend([native.loft("anchor_bone",rings,caps=True,samples=2),
        native.invoke("anchor_asset","manifold.compile_10d",f'{{mesh:anchor_bone,entity_iri:"{ASSET}#reader-anchor"}}')])
    source=ASSET+"#cervical-registered-source"
    r.append(native.invoke("reader","kinetics.compile_skl2_rig",f'{{source:anchor_asset,joints:[{{iri:"{source}",swing_twist_rad:[0,0,0,0]}}]}}'))
    r.append(native.invoke("registered","kinetics.bind_skin_and_morphs",f'''{{source:"retained-cervical",rig:reader.rig,
      binds:[{{iri:"{source}",world_position_m:[0,0,0],world_rotor_wxyz:[1,0,0,0]}}],
      actor_group_iri:"{source}",context_iri:"{ASSET}",method:"envelope",falloff_m:0.1}}'''))
    if bake_source:
        sample_line=r[-1].replace('let registered','let sampling').replace('retained-cervical','sampling-cervical')
        r.append(sample_line)
        r.append(native.invoke('full_detail','manifold.fit_holographic_v2',f'{{mesh:registered.mesh,entity_iri:"{ASSET}"}}'))
    mesh_source='sampling.mesh,base_10d:full_detail' if bake_source else f'registered.mesh,entity_iri:"{ASSET}"'
    source_args=f'mesh:{mesh_source},resolution:{sample_res},padding:0.003'
    if dense:
        source_args='sdf:"dense",base_10d:"retained-cervical"'
        r=r[:2]
    r.append(native.invoke("sealed","manifold.seal_sdf_brick_10d",f'''{{{source_args},
      wall_iri:"{WALL}",lumen_iri:"{NEUTRAL}",narrow_band_voxels:4.0}}'''))
    r.append(native.invoke("rigged","kinetics.compile_skl2_rig",f'{{source:sealed.asset,joints:{rig_joints()}}}'))
    native.execute_vibe(root,native.source(r,{"whole-section-source.10d":"sealed.asset",SLUG+".10d":"rigged.container_10d",SLUG+".sdfb":"sealed.field"}),
                        "whole-native.hmc",[("retained-cervical","10d",source_primary())]+([("sampling-cervical","10d",Path(bake_source))] if bake_source else [])+([('dense','sdf',Path(dense))] if dense else []))
    return root/"export"

def level_surface(n):
    points,faces=native.decode_geometry(SOURCES[n-1])
    m=level_frame([tuple(.01*x for x in p) for p in points],n-1)
    return [tuple(m[i] for i in tri) for tri in faces]

def find_holes(triangles, y):
    rows=surface.cut_contours(triangles,[0,1,0,-y])
    return sorted((r for r in rows["loops"] if r["nestingDepth"]==1 and r["areaMm2"]>4),key=lambda r:r["centroidM"][0])

if __name__=="__main__" and sys.argv[1:2]==["field"]:
    whole_native()

LOCAL={
    "atlas":dict(level=1,y=-1.7,offsets=[-.65,-.3,0,.4,.8],parts=[1],cavity="central"),
    "sagittal":dict(level=4,y=-58,offsets=[-3.8,-2.7,-1.3,0,1.3,2.7,3.8],parts=[1],cavity="central"),
    "coronal":dict(level=5,y=-79,offsets=[-3.7,-2.7,-1,0,1,2.7,3.7],parts=[0,2],cavity="transverse"),
}
SIDES=80

def polygon_inside(poly,point):
    x,z=point
    inside=False
    for (u,v),(s,w) in surface.closed_edges(poly):
        if (v>z)!=(w>z):
            inside^=x<(s-u)*(z-v)/(w-v)+u
    return inside

def radial(center,poly,angle):
    x,z=center
    u,v=math.cos(angle),math.sin(angle)
    hits=[]
    for (p,q),(r,s) in surface.closed_edges(poly):
        a=u*(q-z)-v*(p-x)
        b=u*(s-z)-v*(r-x)
        if (a<0)==(b<0) or a==b:
            continue
        f=a/(a-b)
        t=(p+f*(r-p)-x)*u+(q+f*(s-q)-z)*v
        if t>0:
            hits.append(t)
    if not hits:
        raise ValueError(f"No contour along ray: {center}, {angle}")
    return min(hits)

def anatomically_bounded_profiles(triangles,y_mm,which):
    y=y_mm*.001
    section=surface.cut_contours(triangles,[0,1,0,-y])
    candidates=sorted((c for c in section["loops"] if c["nestingDepth"]==1 and c["areaMm2"]>4),
                      key=lambda c:c["centroidM"][0])
    assert len(candidates)==3 and not section["openVertices"],(y_mm,len(candidates))
    chosen=candidates[which]
    exterior=max((r for r in section["loops"] if r["nestingDepth"]==0),key=lambda r:r["areaMm2"])["sectionCoordinates"]
    cx,_,cz=chosen["centroidM"]
    inside=[]
    outside=[]
    clearance=[]
    for i in range(SIDES):
        a=-math.tau*(i+.371)/SIDES
        u,v=math.cos(a),math.sin(a)
        re=radial((cx,cz),chosen["sectionCoordinates"],a)
        def ray(r):
            return cx+u*r,cz+v*r
        room=radial((cx,cz),exterior,a)-re
        # Prevent the local collar from crossing into a neighbouring foramen.
        for extra in (.0029,.0027,.0025,.0023,.0021,.0019,.0017,.0015,.0013,.0011,.0009,.0007):
            if extra<room*.9 and not any(polygon_inside(p["sectionCoordinates"],ray(re+extra)) for j,p in enumerate(candidates) if j!=which):
                break
        else:
            raise ValueError((y_mm,which,i,"insufficient cortical support",room))
        t=ray(re);w=ray(re+extra)
        inside.append([t[0],y,t[1]])
        outside.append([w[0],y,w[1]])
        clearance.append(extra)
    return inside,outside,min(clearance)

def loft_linear(name,rings,caps=False):
    value=json.dumps([[[round(v,10) for v in p] for p in row] for row in rings],separators=(",",":"))
    return native.invoke(name,"manifold.loft",f'{{sections:{value},interpolation:"linear",samples:1,caps:{str(caps).lower()}}}')

def local_native(name):
    cfg=LOCAL[name]
    root=run_path()/"local-fields"/name
    rows=[NOTICE.replace("# ","// "), 'requires [capability("capability.invoke")];']
    bones=level_surface(cfg["level"])
    parts=[]
    checks=[]
    for j in cfg["parts"]:
        pfx=f"rim_{j}"
        schedules=[anatomically_bounded_profiles(bones,cfg["y"]+off,j) for off in cfg["offsets"]]
        inn,out,finite=map(list,zip(*schedules))
        checks.append(dict(level=cfg["level"],samplingYValuesMm=[cfg["y"]+x for x in cfg["offsets"]],
                           aperture=("right","central","left")[j],minimumIncludedRadialTissueMm=1000*min(finite),
                           localProfilesFromRegisteredSource=True))
        for component,rings in [("outer",out),("inner",inn[::-1]),("lower",[inn[0],out[0]]),("upper",[out[-1],inn[-1]])]:
            var=pfx+"_"+component
            rows.append(loft_linear(var,rings))
            parts.append(var)
    if name=="atlas":
        axis=level_surface(2)
        rings=[]
        for off in (-.61,-.3,0,.4,.75):
            y=.001*(cfg["y"]+off)
            cut=surface.cut_contours(axis,[0,1,0,-y])
            tip=min((q for q in cut["loops"] if q["areaMm2"]>6),key=lambda q:abs(q["centroidM"][0]))
            cx,_,cz=tip["centroidM"]
            ring=[]
            for i in range(SIDES):
                a=-math.tau*(i+.371)/SIDES
                r=radial((cx,cz),tip["sectionCoordinates"],a)
                ring.append([cx+r*math.cos(a),y,cz+r*math.sin(a)])
            rings.append(ring)
        rows.append(loft_linear("axis_dens_crop",rings,caps=True))
        parts.append("axis_dens_crop")
        checks[0]["densTissueWitness"]="C2 native dens contour preserved as a separate cropped tissue island within the atlas central aperture."
    rows.append(native.assemble_vibe("local_parts",parts))
    rows.append(native.invoke("wall_mesh","manifold.realize_instances",'{instances:{prototype:local_parts.mesh,points:[[0,0,0]]}}'))
    root.mkdir(parents=True,exist_ok=True)
    native.save(root/"registered-footprints.json",dict(scope=name,measurements=checks,wholeRegistration=pin(source_primary()),
          levels=[pin(SOURCES[cfg["level"]-1])]+([pin(SOURCES[1])] if name=="atlas" else [])))
    rows.append(native.invoke("sealed","manifold.seal_sdf_brick_10d",f'''{{mesh:wall_mesh,entity_iri:"{ASSET}#{name}-registered-section-source",
      wall_iri:"{WALL}",lumen_iri:"{CAVITIES[cfg["cavity"]]}",resolution:48,padding:0.003,narrow_band_voxels:4.0}}'''))
    native.execute_vibe(root,native.source(rows,{name+"-section-source.10d":"sealed.asset",name+".sdfb":"sealed.field"}),
                        "registered-section.hmc")

if __name__=="__main__" and sys.argv[1:2]==["local"]:
    local_native(sys.argv[2])


class RegisteredGrid:
    """Native signed samples with exact registered surface veto for route edges."""
    def __init__(self,sdf,leaf):
        self.origin,self.pitch,self.size,self.refine,self.distance=surface.field_lattice(sdf)
        self.positions=[[o+i*d for i in range(n)] for o,d,n in zip(self.origin,self.pitch,self.size)]
        self.edges=tuple(tuple(s*x for x in p) for p in product((0,1),repeat=3) if any(p) for s in (-1,1))
        vertices,triangles=native.decode_geometry(leaf)
        self.triangles=[tuple(vertices[i] for i in t) for t in triangles]
        self.index=defaultdict(list)
        for k,tri in enumerate(self.triangles):
            ranges=[]
            for axis,v in enumerate(zip(self.origin,self.pitch,self.size)):
                o,d,n=v
                low=max(0,math.floor((min(p[axis] for p in tri)-o)/d-1e-7))
                high=min(n-1,math.floor((max(p[axis] for p in tri)-o)/d+1e-7))
                ranges.append(range(low,high+1))
            for cell in product(*ranges):
                self.index[cell].append(k)
        self._veto={}
    def world(self,cell):
        return tuple(axis[v] for axis,v in zip(self.positions,cell))
    def cell(self,p):
        return tuple(max(0,min(n-1,round((x-o)/s))) for x,o,s,n in zip(p,self.origin,self.pitch,self.size))
    def inside(self,p):
        return all(0<=i<n for i,n in zip(p,self.size))
    def clear_edge(self,a,b):
        key=min(a,b),max(a,b)
        if key in self._veto:
            return self._veto[key]
        x,y=self.world(a),self.world(b)
        s=native.sub(y,x)
        candidates=self.index.get(tuple(min(i,j) for i,j in zip(a,b)),())
        for k in candidates:
            u,v,w=self.triangles[k]
            e,f=native.sub(v,u),native.sub(w,u)
            p=native.cross(s,f)
            d=native.dot(e,p)
            if abs(d)<1e-16:
                continue
            a0=native.sub(x,u)
            u_=native.dot(a0,p)/d
            if not 0<=u_<=1:
                continue
            c=native.cross(a0,e)
            v_=native.dot(s,c)/d
            hit=native.dot(f,c)/d
            if 0<=v_ and u_+v_<=1 and 1e-7<hit<1-1e-7:
                self._veto[key]=False
                return False
        self._veto[key]=True
        return True
    def tracer(self,start,stop,predicate,boundary=False):
        frontier=deque([start])
        seen={start:None}
        dest=None
        while frontier:
            p=frontier.popleft()
            if p==stop or (boundary and any(i in (0,n-1) for i,n in zip(p,self.size))):
                dest=p
                break
            for d in self.edges:
                q=tuple(v+w for v,w in zip(p,d))
                if q not in seen and self.inside(q) and predicate(self.world(q)) and self.distance(q)>0 and self.clear_edge(p,q):
                    seen[q]=p
                    frontier.append(q)
        if dest is None:
            raise ValueError(f"No positive mesh-clear route from {self.world(start)} to {self.world(stop) if stop else 'boundary'}")
        result=[]
        while dest is not None:
            result.append(dest)
            dest=seen[dest]
        result.reverse()
        return {"nodeCount":len(result),"pitchM":self.pitch,"pathGrid":result,
            "verticesM":[self.world(p) for p in result],"minimumSignedM":min(self.distance(p) for p in result),
            "meshWallIntersections":0}

def whole_folder():
    return run_path()/os.environ.get('W73_WHOLE_FIELD_FOLDER','whole-fields')/"export"

def assay_signed():
    folder=whole_folder()
    leaf=folder/(SLUG+".10d")
    sdf=folder/(SLUG+".sdfb")
    model=RegisteredGrid(sdf,leaf)
    study=json.loads((run_path()/"geometry/axial-levels.json").read_bytes())["rows"]
    data={}
    for kind in ("right","central","left"):
        centroids=[r["apertures"][kind]["centroidM"] for r in study]
        seeds=[]
        meshtris=surface.mesh_surface(leaf)
        negative_controls=[]
        for r,c in zip(study,centroids):
            ix,iy,iz=model.cell(c)
            actual_y=model.positions[1][iy]
            loops=surface.cut_contours(meshtris,[0,1,0,-actual_y])["loops"]
            wanted=min((q for q in loops if q["nestingDepth"]==1),
                       key=lambda q:math.dist((q["centroidM"][0],q["centroidM"][2]),(c[0],c[2])))
            candidates=[]
            bone_nodes=[]
            for x in range(max(0,ix-14),min(model.size[0],ix+15)):
                for z in range(max(0,iz-17),min(model.size[2],iz+18)):
                    cell=x,iy,z
                    p=model.world(cell)
                    projected=p[0],p[2]
                    val=model.distance(cell)
                    if val>0 and polygon_inside(wanted["sectionCoordinates"],projected):
                        candidates.append((math.dist((p[0],p[2]),(c[0],c[2])),cell))
                    if val<-.00035 and sum(polygon_inside(q["sectionCoordinates"],projected) for q in loops)%2:
                        bone_nodes.append((math.dist(projected,(c[0],c[2])),val,cell))
            assert candidates and bone_nodes,(kind,r["level"],actual_y)
            seeds.append(min(candidates)[1])
            _,tissue,node=min(bone_nodes)
            negative_controls.append(dict(level=r["level"],pointM=model.world(node),distanceM=tissue))
        def corridor(anchor_a,anchor_b,width_scale=1.):
            y_low=min(anchor_a[1],anchor_b[1])
            y_hi=max(anchor_a[1],anchor_b[1])
            x1,y1,z1=anchor_a
            x2,y2,z2=anchor_b
            def accept(p):
                x,y,z=p
                if not y_low-.004<=y<=y_hi+.004:
                    return False
                t=min(1,max(0,(y-y1)/(y2-y1)))
                x0,z0=x1+(x2-x1)*t,z1+(z2-z1)*t
                if kind=="left" and x<.012 or kind=="right" and x>-.012 or kind=="central" and abs(x)>.011:
                    return False
                rx=(.0052 if kind!="central" else .0075)*width_scale
                rz=(.0055 if kind!="central" else .0080)*width_scale
                return (x-x0)**2/rx**2+(z-z0)**2/rz**2<1
            return accept
        runs=[]
        for j,(a,b) in enumerate(zip(seeds,seeds[1:]),1):
            p,q=model.world(a),model.world(b)
            try:
                route=model.tracer(a,b,corridor(p,q))
            except ValueError:
                route=model.tracer(a,b,corridor(p,q,1.45))
            runs.append(dict(fromLevel=j,toLevel=j+1,**route))
        exits={}
        for j,seed in [(0,seeds[0]),(6,seeds[-1])]:
            cx,cy,cz=model.world(seed)
            def intended_port(p):
                x,y,z=p
                return abs(x-cx)<.005 and abs(z-cz)<.006 and (y>=cy-.002 if j==0 else y<=cy+.002)
            exits["superiorC1" if j==0 else "inferiorC7"]=model.tracer(seed,None,intended_port,boundary=True)
        j=3
        cx,cy,cz=model.world(seeds[j])
        def interspace(p):
            x,y,z=p
            return -.082<y<-.056 and (y<-.061 or (abs(x-cx)<.005 and abs(z-cz)<.006))
        exits["c4C5InterlevelToExterior"]=model.tracer(seeds[j],None,interspace,boundary=True)
        data[kind]={"anchors":[{"vertebralLevel":i+1,"pointM":model.world(q),"signedM":model.distance(q)} for i,q in enumerate(seeds)],
                    "interlevelRoutes":runs,"externalEnds":exits,"boneControls":negative_controls}
    out=run_path()/"signed-physical-routes.json"
    native.save(out,dict(primary=pin(leaf),field=pin(sdf),sampleDimensions=model.size,topologicalNeighborCount=14,
                         routes=data,scope="The three osseous corridors have route witnesses through every level. They exchange with exterior at interlevel windows and the two series ends. Every sampled route edge is vetoed if it intersects registered bone."))
    print([(k,min(p["minimumSignedM"] for p in v["interlevelRoutes"])) for k,v in data.items()],flush=True)

if __name__=="__main__" and sys.argv[1:2]==["signed"]:
    assay_signed()

CUTS={
 "midsagittal-c1-c7-column":("whole",[1,0,0,0]),
 "coronal-bilateral-transverse-foramina":("whole",[0,0,1,-.0038]),
 "axial-atlas-axis-odonto-arch-full-control":("whole",[0,1,0,.0017]),
 "axial-atlas-axis-odonto-arch":("atlas",[0,1,0,.0017]),
}
for angle in (72,76,80,84,88):
    c,s=math.cos(math.radians(angle)),math.sin(math.radians(angle))
    CUTS[f"midsagittal-c1-c7-column-oblique-c4-{angle}deg"]=("sagittal",[c,s,0,.058*s])
    CUTS[f"coronal-bilateral-transverse-foramina-oblique-c5-{angle}deg"]=("coronal",[0,s,c,.079*s-.0038*c])

def cut_inputs(scope):
    if scope=="whole":
        return whole_folder()/"whole-section-source.10d"
    return run_path()/"local-fields"/scope/"export"/(scope+"-section-source.10d")

def produce_cuts():
    complete=cut_inputs("whole").exists()
    out=run_path()/("sections-native" if complete else "sections-local-trial")
    rows=[NOTICE.replace("# ","// "), 'requires [capability("capability.invoke")];']
    outputs={}
    for i,(key,(scope,plane)) in enumerate(CUTS.items()):
        if not complete and scope=="whole":
            continue
        var=f"cut_{i}"
        rows.append(native.invoke(var,"manifold.configure_interactive_cutaway",f'{{source:"{scope}",plane_abcd:{json.dumps(plane)}}}'))
        outputs[f"sections/{key}.json"]=var+".descriptor"
    native.execute_vibe(out,native.source(rows,outputs),"sections.hmc",
        [(s,"10d",cut_inputs(s)) for s in (("atlas","sagittal","coronal","whole") if complete else ("atlas","sagittal","coronal"))])
    for key,(source,plane) in CUTS.items():
        if not complete and source=="whole":
            continue
        p=out/"export/sections"/(key+".json")
        q=json.loads(p.read_bytes())
        print(key,q["cut_wall_triangles"],q["lumen_triangles"],flush=True)

def descriptor(key):
    folder="sections-native" if (run_path()/"sections-native/sections.hmc").exists() else "sections-local-trial"
    return run_path()/folder/"export/sections"/(key+".json")

def choose_sections(require_controls=True):
    full=surface.mesh_surface(source_primary())
    result={}
    for prescribed,scope,base_normal in [
        ("midsagittal-c1-c7-column","sagittal",[1,0,0]),
        ("coronal-bilateral-transverse-foramina","coronal",[0,0,1]),
        ("axial-atlas-axis-odonto-arch","atlas",[0,1,0]),
    ]:
        candidates=[prescribed] if scope=="atlas" else [k for k,(s,_) in CUTS.items() if s==scope]
        reference=prescribed+"-full-control" if scope=="atlas" else prescribed
        control=descriptor(reference)
        old=json.loads(control.read_bytes()) if control.exists() else None
        if require_controls:
            assert old and old["cut_wall_triangles"]>=200,(reference,old and old["cut_wall_triangles"])
        ident=CAVITIES[LOCAL[scope]["cavity"]]
        localmesh=surface.mesh_surface(cut_inputs(scope))
        expected=2 if scope=="coronal" else 1
        for member in candidates:
            src=descriptor(member)
            cut=json.loads(src.read_bytes())
            assert cut["source_sha256"]==pin(cut_inputs(scope))["sha256"]
            if cut["lumen_triangles"]<350 or cut["cut_wall_triangles"]<200:
                continue
            groups=[g for g in cut["pick_groups"] if g["surface_region"]==2]
            if {g["iri"] for g in groups}!={ident}:
                continue
            plane=cut["plane_abcd"]
            here=surface.cut_contours(localmesh,plane)
            parent=surface.cut_contours(full,plane)
            local=[q for q in here["loops"] if q["nestingDepth"]==1 and q["areaMm2"]>3]
            candidates_full=[q for q in parent["loops"] if q["nestingDepth"]==1 and q["areaMm2"]>3]
            if len(local)!=expected or here["openVertices"]:
                continue
            matched=[]
            for local_void in local:
                q=min(candidates_full,key=lambda v:math.dist(v["centroidM"],local_void["centroidM"]))
                delta=1000*math.dist(q["centroidM"],local_void["centroidM"])
                frac=abs(q["areaMm2"]-local_void["areaMm2"])/q["areaMm2"]
                if delta>1.2 or frac>.09:
                    break
                matched.append(dict(localAreaMm2=local_void["areaMm2"],wholeAreaMm2=q["areaMm2"],
                        relativeDifference=frac,centroidRegistrationMm=delta,wholeCentreM=q["centroidM"]))
            if len(matched)!=expected:
                continue
            islands=[q["areaMm2"] for q in here["loops"] if q["nestingDepth"]==2]
            if scope=="atlas":
                assert len(islands)==1 and 20<islands[0]<60,islands
            theta=math.degrees(math.acos(min(1,max(-1,sum(x*y for x,y in zip(plane,base_normal))))))
            result[prescribed]=dict(selected=member,planeAbcd=plane,angleDegrees=theta,
                referenceDescriptor=pin(control) if old else None,referencePlane=old["plane_abcd"] if old else None,
                referenceWallTriangles=old["cut_wall_triangles"] if old else None,referenceNeutralLumenTriangles=old["lumen_triangles"] if old else None,
                source=pin(cut_inputs(scope)),descriptor=pin(src),wallTriangles=cut["cut_wall_triangles"],
                lumenTriangles=cut["lumen_triangles"],lumenIri=ident,actualMatchedContours=matched,densTissueIslandsMm2=islands,
                registration="The localized field follows measured native aperture boundaries in the full primary metric chart. All additional whole-field contours remain neutral.")
            break
        assert prescribed in result,(prescribed,[(k,json.loads(descriptor(k).read_bytes())["lumen_triangles"]) for k in candidates])
    return result

if __name__=="__main__" and sys.argv[1:2]==["cuts"]:
    produce_cuts()
if __name__=="__main__" and sys.argv[1:2]==["choose"]:
    print(json.dumps(choose_sections(),indent=2),flush=True)

def landmarks_and_pose():
    out=run_path()/"motion"
    out.mkdir(exist_ok=True)
    regional=[]
    for n in range(3,8):
        bone=level_surface(n)
        y0,z0=(.001*v for v in POSE[n-1][1:3])
        cut=surface.cut_contours(bone,[0,1,0,-y0])
        outer=max(cut["loops"],key=lambda r:r["areaMm2"])["sectionCoordinates"]
        distal=[1000*(surface.z_extent(outer,x/1000)[0]-z0) for x in (-3,0,3)]
        bifidity=[distal[1]-distal[i] for i in (0,2)]
        if n<7:
            assert min(bifidity)>1.6,(n,distal)
        else:
            assert max(bifidity)<-1.6,(n,distal)
        def top(x,z):
            hits=[]
            for a,b,c in bone:
                u,v=native.sub(b,a),native.sub(c,a)
                det=u[0]*v[2]-u[2]*v[0]
                if abs(det)<1e-15:
                    continue
                p,q=x-a[0],z-a[2]
                s,t=(p*v[2]-q*v[0])/det,(u[0]*q-u[2]*p)/det
                if min(s,t)>=0 and s+t<=1:
                    hits.append(a[1]+s*u[1]+t*v[1])
            return max(hits)
        baseline=top(0,z0+.008)
        relief=[1000*(top(x,z0+.008)-baseline) for x in (-.011,.011)]
        assert min(relief)>2.,(n,relief)
        regional.append(dict(level=n,posteriorBoundaryAtMinus3CentrePlus3Mm=distal,
             pairedSpinousCleftDepthMm=bifidity,uncinateRidgeAboveMidBodyMm=relief))
    assert regional[-2]["posteriorBoundaryAtMinus3CentrePlus3Mm"][1]-regional[-1]["posteriorBoundaryAtMinus3CentrePlus3Mm"][1]>6.
    atlas_axis=surface.cut_contours(surface.mesh_surface(source_primary()),[0,1,0,.0017])
    dens=max((r for r in atlas_axis["loops"] if r["nestingDepth"]==2),key=lambda r:r["areaMm2"])
    cx,cy,cz=dens["centroidM"]
    amplitude=math.radians(5)
    c,s=math.cos(amplitude),math.sin(amplitude)
    pose=out/"cervical-rotation-five-degrees.obj"
    max_movement=0
    for n,path in enumerate(SOURCES):
        points,faces=native.decode_geometry(path)
        moved=level_frame([tuple(v*.01 for v in p) for p in points],n)
        if n==0:
            old=moved
            moved=[(cx+c*(x-cx)+s*(z-cz),y,cz-s*(x-cx)+c*(z-cz)) for x,y,z in old]
            max_movement=max(math.dist(a,b) for a,b in zip(old,moved))
        if n==0:
            frames=[]
        frames.append((moved,faces))
    if not pose.exists():
        with pose.open("x",encoding="utf-8",newline="\n") as stream:
            stream.write(NOTICE)
            start=1
            for i,(points,faces) in enumerate(frames,1):
                stream.write(f"o C{i}\n")
                for p in points:
                    stream.write("v "+" ".join(f"{v:.11g}" for v in p)+"\n")
                for face in faces:
                    stream.write("f "+" ".join(str(v+start) for v in face)+"\n")
                start+=len(points)
    convert(pose,out/"native","tested-c1-c2-rotation")
    leaf=out/"native/cervical-rotation-five-degrees-archetype.10d"
    alternate=native.decode_geometry(leaf)
    stats=native.inspect_leaf(leaf)
    cross=native.intersection_screen(alternate)
    assert not cross["properNonAdjacentCrossings"] and len(stats["shells"])==7,cross
    base=native.decode_geometry(source_primary())
    assert base[1]==alternate[1]
    n1=len(frames[0][0])
    drift=max(math.dist(p,q) for p,q in zip(base[0][n1:],alternate[0][n1:]))
    assert drift<6e-6 and max_movement>.002,(drift,max_movement)
    native.save(out/"lordosis-rotation-and-landmarks.json",dict(rest=pin(source_primary()),testedPose=pin(leaf),
        atlasAxisDensCentreM=dens["centroidM"],atlasAxisDensAreaMm2=dens["areaMm2"],C3toC7Morphology=regional,
        levelPositionsAndPitch=POSE,jointAngleDegrees=5,rotatedLevel="C1",unchangedNativeC2ToC7MaximumQuantizationDriftMm=1000*drift,
        maximumAtlasPointDisplacementMm=1000*max_movement,properCrossings=cross["properNonAdjacentCrossings"],
        limits="Executable rigid five-degree teaching yaw about the source-measured dens axis. No physical ligaments, facet contacts, dynamic loads, or normative motion ranges."))
    print("Landmarks and rigid motion passed",flush=True)

if __name__=="__main__" and sys.argv[1:2]==["motion"]:
    landmarks_and_pose()

