# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Inspect welded native components and proper triangle crossings within the producer root."""
from collections import defaultdict,Counter
from pathlib import Path
import sys
import author as a

def data(path):
    pts,faces,lo,hi=a.A["mesh_sections"](path)
    xyz=[tuple(m+(M-m)*t/65535 for m,M,t in zip(lo,hi,point)) for point in pts]
    pooled={p:i for i,p in enumerate(xyz)}
    faces=[tuple(pooled[xyz[i]] for i in face) for face in faces]
    return xyz,faces

def cross(u,v):
    return u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]

def components(path):
    pts,faces=data(path)
    weld_edges=Counter(); oriented=Counter(); network=defaultdict(set); attached=defaultdict(list); zero=0
    for n,f in enumerate(faces):
        if len(set(f))<3:zero+=1
        for i,j in zip(f,f[1:]+f[:1]):
            key=tuple(sorted((i,j)))
            weld_edges[key]+=1
            oriented[key]+=1 if i<j else -1
            network[i].add(j);network[j].add(i)
            attached[i].append(n)
    runs=[]
    unexplored=set(network)
    while unexplored:
        path=[unexplored.pop()]
        for x in path:
            for y in network[x]&unexplored:
                unexplored.remove(y);path.append(y)
        coords=[pts[i] for i in path]
        ids={j for i in path for j in attached[i]}
        cap=set(path)
        edges=[e for e in weld_edges if e[0] in cap]
        volume=0
        for i in ids:
            x,y,z=(pts[p] for p in faces[i])
            volume+=sum(u*v for u,v in zip(x,cross(y,z)))/6
        runs.append({"faces":len(ids),"vertices":len(path),"edges":len(edges),"signedVolumeMm3":volume*1e9,
          "euler":len(path)-len(edges)+len(ids),"kindCounts":dict(Counter(weld_edges[e] for e in edges)),
          "unbalancedOrientedEdges":sum(bool(oriented[e]) for e in edges),
          "boundsMm":[[ext(p[k] for p in coords)*1000 for k in range(3)] for ext in (min,max)]})
    bad=[(edge,val,oriented[edge],[[round(v*1e3,4) for v in pts[i]] for i in edge]) for edge,val in weld_edges.items() if val!=2 or oriented[edge]]
    return {"faces":len(faces),"collapsedFaces":zero,"componentCount":len(runs),"components":runs,"badEdgesCount":len(bad),"badEdgeExamples":bad[:130]}

if __name__=="__main__":
    for stage in sys.argv[1:] or ["selected-native"]:
        path=a.ROOT/stage/"witness/export/geometry-witness.10d"
        scratch=a.ROOT/(stage.replace("/","-")+"-qa");scratch.mkdir(exist_ok=True)
        copy=scratch/"geometry-witness.10d"
        if not copy.exists():copy.write_bytes(path.read_bytes())
        out=components(copy)
        print({k:v for k,v in out.items() if k!="badEdgeExamples"},flush=True)
        a.W(scratch/"welded-topology.json",a.RIGHTS(**out))
        a.A["surface_pair_screen"](copy)
