# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Construct a topology-preserving same-frame backup field sampling scaffold."""
from collections import Counter
import heapq
import math

import author as a


def compact():
    native=a.native
    source=a.source_primary()
    points,raw=native.decode_geometry(source)
    faces=dict(enumerate(raw))
    neighbors=[set() for _ in points]
    incident=[set() for _ in points]
    for index,face in faces.items():
        for i in face:
            incident[i].add(index)
            neighbors[i].update(j for j in face if i!=j)

    def edge_length(p,q):
        return math.dist(points[p],points[q])

    queue=[(edge_length(i,j),i,j) for i,near in enumerate(neighbors) for j in near if i<j]
    heapq.heapify(queue)
    longest=0.
    protected_mm=[(26.82,-13.60,-1.47),(-24.28,-52.15,2.66),(-24.80,-72.56,-0.23),
        (25.03,-84.62,3.84),(-26.82,-94.15,-0.01),(-14.90,-93.46,11.22),
        (-27.57,-118.79,-1.79),(-26.85,-133.39,-4.00),(-14.72,-117.47,5.74),(27.82,-132.77,-1.61)]
    limits=[(min(v[i] for v in points),max(v[i] for v in points)) for i in range(3)]
    locks=[any(math.dist(tuple(1000*x for x in p),q)<4.8 for q in protected_mm)
            or (-.022<p[0]<-.008 and -.098<p[1]<-.089 and .003<p[2]<.017)
            or any(abs(p[i]-v)<1e-9 for i,axis in enumerate(limits) for v in axis) for p in points]
    while queue and len(faces)>24000:
        length,i,j=heapq.heappop(queue)
        if length>.0011:
            break
        if locks[i] or locks[j] or j not in neighbors[i] or length!=edge_length(i,j):
            continue
        shared=incident[i]&incident[j]
        if len(shared)!=2 or len(neighbors[i]&neighbors[j])!=2:
            continue
        midpoint=tuple((x+y)/2 for x,y in zip(points[i],points[j]))
        valid=True
        for key in (incident[i]|incident[j])-shared:
            p,q,r=(points[k] for k in faces[key])
            before=native.cross(native.sub(q,p),native.sub(r,p))
            p,q,r=(midpoint if k in (i,j) else points[k] for k in faces[key])
            after=native.cross(native.sub(q,p),native.sub(r,p))
            if native.dot(before,after)<=.2*math.sqrt(native.dot(before,before)*native.dot(after,after)):
                valid=False
                break
        if not valid:
            continue
        old=neighbors[i]|neighbors[j]
        for key in sorted(shared):
            for k in faces.pop(key):
                incident[k].discard(key)
        for key in list(incident[j]):
            faces[key]=tuple(i if k==j else k for k in faces[key])
            incident[i].add(key)
        points[i]=midpoint
        longest=max(longest,length)
        incident[j].clear()
        for k in old|{i}:
            neighbors[k]={v for f in incident[k] for v in faces[f] if v!=k}
        for k in neighbors[i]:
            heapq.heappush(queue,(edge_length(i,k),min(i,k),max(i,k)))
    edge_counts=Counter(tuple(sorted(pair)) for face in faces.values() for pair in zip(face,(*face[1:],face[0])))
    assert set(edge_counts.values())=={2}
    tags=sorted({i for f in faces.values() for i in f})
    remap={tag:i+1 for i,tag in enumerate(tags)}
    out=a.run_path()/'sampling-compact-d'
    out.mkdir(exist_ok=True)
    mesh=out/'compact.obj'
    if not mesh.exists():
        with mesh.open('x',encoding='utf-8') as f:
            f.write(a.NOTICE+'\n')
            for i in tags:
                f.write('v '+' '.join(map(str,points[i]))+'\n')
            for face in faces.values():
                f.write('f '+' '.join(str(remap[i]) for i in face)+'\n')
    a.convert(mesh,out/'native','closed-registered-field-scaffold')
    leaf=out/'native/compact-archetype.10d'
    output=native.intersection_screen(native.decode_geometry(leaf))
    assert not output['properNonAdjacentCrossings'],output
    native.save(out/'compaction.json',dict(source=a.pin(source),compact=a.pin(leaf),longestEdgeMm=1000*longest,
                faceCount=len(faces),screen=output,protectedPriorCrossingAreasMm=protected_mm,
                scope='Sampling scaffold only. The native display surface keeps all 66,536 original registered faces.'))
    print('compacted verified',len(faces),flush=True)


if __name__=='__main__':
    compact()
