# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Audit the measured male duct shell and verify the canonical native deliverables."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from math import dist
from itertools import product
from pathlib import Path
import json,os,runpy,struct,subprocess,sys,time
import author as a
import semantics as s
import mesh_review as m

ROOT=a.ROOT
F=a.READY
R=ROOT/"repair-native"
A=a.A
SYN=A["SYNTH"]
PRIMARY=R/"primary/export"/a.LEAF
FIELD=R/"primary/export"/a.FIELD
CUT=R/"sections/export"
CAP=runpy.run_path(str(a.BASE/"anatomy-wave71/atlas-coverage-matrix-r2/supervisor/inspect-native-caps.py"))
W74=Path("C:/github/anatomy/working/medical-atlas/production-wave-74-dispatch")

READ=lambda p:json.loads(p.read_text(encoding="utf-8-sig"))
ROLES=("prostate","vas","vas-right","junction-left","junction-right","diagnostic")

def source(role):return R/role/"export"/(role+".10d")
def field(role):return source(role).with_suffix(".sdfb")
def qhash(name):
    h=0xcbf29ce484222325
    for b in name.encode():h=((h^b)*0x100000001b3)&0xffffffffffffffff
    return h&0x0fffffffffffffff

def rig(p):
    b=A["section_bytes"](p,16)
    c=A["section_bytes"](p,8)
    n=struct.unpack_from("<H",b,8)[0]
    assert b[:4]==b"SKL2" and n==len(a.RIG_ROWS)
    lookup={name:i for i,(name,_) in enumerate(a.RIG_ROWS)}
    rows=[]
    for slot,((name,parent)) in enumerate(a.RIG_ROWS):
        id,up=struct.unpack_from("<QH",b,32+slot*64)
        iri=a.IRI+"#"+name
        assert id==qhash(iri) and up==lookup.get(parent,65535) and iri.encode() in c
        rows.append({"iri":iri,"slot":slot,"parentSlot":up})
    return rows

def contour(leaf,plane):
    return A["cut_contours"](A["mesh_surface"](leaf),plane)

def point(lattice,q):return A["sample_tetra"](lattice,q)

def signed(role,paths):
    lattice=A["field_lattice"](field(role))
    results={}
    for label,coords in paths.items():
        report=A["signed_series"](lattice,coords,step=.12)
        results[label]={"pointsMm":coords,**report}
    return results

def branch_probe():
    uro=[(0,-10,4.2),(0,-16,4),(0,-22,4),(0,-24,4)]
    left=[(7,22,-9),(6.7,19,-8.6),(5.7,15,-7),(4.2,9.2,-3),
          (3.45,7.3,-2.5),(2.75,5,.15),(1.55,3,4)]
    right=[(-7,22,-9),(-6.7,19,-8.6),(-5.7,15,-7),(-4.2,3.2,-3),
           (-3.45,1.3,-2.5),(-2.75,-1,.15),(-1.55,-3,4)]
    paths=signed("prostate",{"urethra-apical-exit":uro,"left-ejaculatory-to-separate-ostium":left,
                             "right-ejaculatory-to-separate-ostium":right})
    assert all(r["positivePath"] for r in paths.values()),paths
    def vas_path(side,role):
        pts,_=a.paired_path(side)
        selected=pts[32:37]
        exit=(selected[0][0],selected[0][1]-1.45,selected[0][2]-.15)
        return signed(role,{"same-shaft-to-caudal-dissection-rim":[*reversed(selected),exit]})["same-shaft-to-caudal-dissection-rim"]
    leg={k:vas_path(sign,k) for k,sign in (("vas",1),("vas-right",-1))}
    for note in leg.values():assert note["positivePath"],note
    junctions={}
    for role,sgn in (("junction-left",1),("junction-right",-1)):
        def sided(pts):return [(sgn*x,y,z) for x,y,z in pts]
        join=[(9.4,28,-9.95),(8.7,26,-9.75),(7,22,-9)]
        via=[(5.7,38.5,-11.56),(5.8,35.9,-11.4),(7,32.4,-10.35),(8.5,30,-10.2)]
        gland=[(31.4,62,-22),(29.4,59,-20.2),(25.6,55,-18.7),(24.7,52,-20.8),
               (20.9,48,-20.5),(20.5,45,-18),(18.5,41,-17),(15.7,37,-15.15),
               (14.5,34.4,-13.2),(12.6,32.1,-11.5),(11.1,30,-10.2)]
        proof=signed(role,{"ampulla-to-ejaculatory-stem":sided(via+join),
                           "seminal-vesicle-to-ejaculatory-stem":sided(gland+join)})
        assert all(row["positivePath"] for row in proof.values()),(role,proof)
        junctions[role]={"source":a.PIN(source(role)),"field":a.PIN(field(role)),"paths":proof}
    return {"prostate":paths,"spermatic":leg,"sameSideSeminalAmpullaryJunctions":junctions}

def ap_wall_ray(mesh, x, y):
    hits=[]
    for u,v,w in mesh:
        ax,bx=v[0]-u[0],w[0]-u[0]
        ay,by=v[1]-u[1],w[1]-u[1]
        d=ax*by-ay*bx
        if abs(d)<1e-12:continue
        a0=((x-u[0])*by-(y-u[1])*bx)/d
        b0=(ax*(y-u[1])-ay*(x-u[0]))/d
        if a0>=0 and b0>=0 and a0+b0<=1:
            hits.append(u[2]+a0*(v[2]-u[2])+b0*(w[2]-u[2]))
    return sorted({round(z*1000,5) for z in hits})

def anatomy():
    lattice=A["field_lattice"](field("prostate"))
    zones={}
    for label,where in a.ZONES.items():
        xyz=tuple(x*1000 for x in where)
        value=point(lattice,xyz)
        assert value is not None and value<0,(label,xyz,value)
        zones[label]={"anchorM":where,"signedDistanceMm":value*1000}
    separators={}
    for where in ((0,20,-9),(0,15,-8),(0,9,-6)):
        q=point(lattice,where)
        assert q is not None and q<0,(where,q)
        separators[",".join(map(str,where))]=q*1000
    whole=A["field_lattice"](FIELD)
    preserved={}
    for mm,name in [((24.1,-66,5.35),"left-testis-parenchyma"),((-24.1,-66,5.35),"right-testis-parenchyma"),
                    ((22,-66,-3),"left-posterior-mediastinal-context"),((-22,-66,-3),"right-posterior-mediastinal-context"),
                    ((9.3,-27.6,-.6),"left-bulbourethral-gland"),((-9.3,-27.6,-.6),"right-bulbourethral-gland")]:
        value=point(whole,mm)
        assert value is not None and value<0,(name,mm,value)
        preserved[name]={"anchorMm":mm,"signedDistanceMm":value*1000}
    # Discretized teaching territory map stays within native negative stroma and never recasts a zone as empty.
    mask=defaultdict(list)
    for x,y,z in product(range(-24,25,2),range(-20,22,2),range(-18,18,2)):
        value=point(lattice,(x,y,z))
        if value is None or value>=0:continue
        if z>9+.07*y:
            region="anterior-fibromuscular-stroma"
        elif y>=-2 and (x/9)**2+((z-4)/7)**2<=1:
            region="transition-zone"
        elif y>=-4 and z<0 and abs(x)<4+.32*(y+4) and z>-12-.15*(y+4):
            region="central-zone"
        else:
            region="peripheral-zone"
        mask[region].append((x,y,z))
    zone_volume={k:{"signedSolidSampleCount":len(v),
                   "sampleBoundingBoxMm":[[f(p[i] for p in v) for i in range(3)] for f in (min,max)]}
                 for k,v in mask.items()}
    assert set(zone_volume)=={"anterior-fibromuscular-stroma","transition-zone","central-zone","peripheral-zone"}
    wall=A["mesh_surface"](source("prostate"))
    profile=[]
    for y in (-.010,-.007,-.006,-.005,0.,.005,.01):
        events=ap_wall_ray(wall,.00025,y)
        posterior=max((z for z in events if z<4),default=None)
        anterior=min((z for z in events if z>4),default=None)
        profile.append({"stationYMm":y*1000,"midlineRayXMm":.25,"posteriorUrethralWallMm":posterior,
                        "anteriorUrethralWallMm":anterior,"allNativeCrossingsMm":events})
    return {"prostateMcNealZoneAnchors":zones,"approximateZoneSupportInIntactSolid":{"strideMm":2,"territories":zone_volume},"posteriorUrethralProfileNearVerumontanum":profile,"testisAndGlandTissue":preserved,"interEjaculatoryTissueSeparatorsMm":separators,
        "zoneInterpretation":"The whole continuous prostatic tissue is retained. Four approximate gross teaching zones are separately localized by native signed tissue anchors in their appropriate periurethral, circum-ejaculatory, peripheral and anterior locations. Microscopic zone boundaries and tissue volume fractions are open.",
        "tunicaAlbuginea":"Testicular outer fibrous surface, no fictional tunical cavity; paired posterior intratesticular fibrous mediastinal sites remain solid tissue.",
        "bulbourethral":"Two physically separate pea-shaped tissue bodies below the prostate apex. Their tiny secretory ducts and flow are outside scope."}

def sections():
    result={}; controls={}
    for name,plane in a.EXACT.items():
        p=CUT/"diagnostics"/(name+".json")
        d=READ(p)
        assert d["source_sha256"]==a.PIN(source("diagnostic"))["sha256"] and d["cut_wall_triangles"]>=200
        assert {r["iri"] for r in d["pick_groups"] if r["surface_region"]==2}<={a.NEUTRAL}
        controls[name]={"member":"outputs/diagnostics/"+p.name,"descriptor":a.PIN(p),"source":a.PIN(source("diagnostic")),
             "plane":plane,"wallTriangles":d["cut_wall_triangles"],"unassignedPositiveTriangles":d["lumen_triangles"]}
    for name,(role,plane) in a.PICKS.items():
        p=CUT/"sections"/(name+".json"); d=READ(p)
        src=source(role);dst=field(role)
        selected=a.URO if role=="prostate" else a.SPERM
        assert d["source_sha256"]==a.PIN(src)["sha256"] and d["cut_wall_triangles"]>=200
        assert {r["iri"] for r in d["pick_groups"] if r["surface_region"]==2}=={selected}
        assert d["lumen_triangles"]>=350,(name,d["lumen_triangles"])
        mesh=contour(src,plane)
        assert len(mesh["cavities"])==1 and not mesh["openVertices"],(name,mesh["cavities"])
        bound=mesh["cavities"][0]
        all=contour(PRIMARY,plane)["cavities"]
        same=min(all,key=lambda c:dist(c["centroidM"],bound["centroidM"]))
        assert dist(same["centroidM"],bound["centroidM"])<.0001 and abs(same["areaMm2"]-bound["areaMm2"])<.15,(name,same,bound)
        caps=CAP["section_caps"](dst,plane)
        assert len(caps)==1 and caps[0]["triangles"]==d["lumen_triangles"],(name,caps,d["lumen_triangles"])
        result[selected]={"member":"outputs/sections/"+p.name,"descriptor":a.PIN(p),"source":a.PIN(src),"field":a.PIN(dst),
          "sourceMember":"outputs/registered-sources/"+src.name,"plane":plane,"nativeWallTriangles":d["cut_wall_triangles"],
          "genuineLumenTriangles":caps[0]["triangles"],"offTargetRendererCaps":0,"meshEnclosedPlanarOpening":bound,
          "registeredPrimaryOpening":same,"nativeFieldCap":caps[0],"scope":"A single true bounded transverse cap. The lumen opens along the route in depth."}
    p=CUT/"supplemental"/(a.RIGHT_VAS_SECTION+".json")
    desc=READ(p)
    src=source("vas-right")
    assert desc["source_sha256"]==a.PIN(src)["sha256"] and desc["cut_wall_triangles"]>=200
    assert {r["iri"] for r in desc["pick_groups"] if r["surface_region"]==2}=={a.SPERM}
    right=contour(src,a.RIGHT_VAS_PLANE)
    assert not right["openVertices"] and len(right["cavities"])==1
    nose=right["cavities"][0]
    comparison=min(contour(PRIMARY,a.RIGHT_VAS_PLANE)["cavities"],key=lambda x:dist(x["centroidM"],nose["centroidM"]))
    assert dist(comparison["centroidM"],nose["centroidM"])<.0001 and abs(comparison["areaMm2"]-nose["areaMm2"])<.15
    comp=CAP["section_caps"](field("vas-right"),a.RIGHT_VAS_PLANE)
    assert len(comp)==1 and comp[0]["triangles"]==desc["lumen_triangles"]
    supplement={"descriptor":a.PIN(p),"member":"outputs/supplemental/"+p.name,"source":a.PIN(src),"field":a.PIN(field("vas-right")),
                 "plane":a.RIGHT_VAS_PLANE,"targetIri":a.SPERM,"genuineLumenTriangles":desc["lumen_triangles"],
                 "nativeWallTriangles":desc["cut_wall_triangles"],"nativeFieldCap":comp[0],"registeredPrimaryOpening":comparison,
                 "meshEnclosedPlanarOpening":nose,"offTargetRendererCaps":0}
    return controls,result,supplement

def qa():
    info=A["identity_from_10d"](PRIMARY)
    assert info["mesh_triangle_count"]>=5500 and all(info["has_"+k] for k in ("holo","cbld","sdfb","skl2"))
    assert A["section_bytes"](PRIMARY,24)==FIELD.read_bytes()
    assert struct.unpack_from("<3I",FIELD.read_bytes(),40)==(7,7,7)
    assert A["mesh_sections"](PRIMARY)==A["mesh_sections"](source("diagnostic"))
    topology=m.components(PRIMARY)
    assert topology["badEdgesCount"]==0 and not topology["collapsedFaces"] and topology["componentCount"]==5
    assert any(x["euler"]==-8 for x in topology["components"]) and all(x["signedVolumeMm3"]>0 for x in topology["components"])
    witness=R/"witness/export/geometry-witness.10d"
    assert A["mesh_sections"](PRIMARY)==A["mesh_sections"](witness), "The signed source changed the clean selected geometry"
    crossing=ROOT/"repair-native-qa/triangle-crossings.json"
    check=READ(crossing)
    assert not check["nonAdjacentCrossings"],len(check["nonAdjacentCrossings"])
    preflight=ROOT/"regional-preflight-readback.json"
    if preflight.exists():
        proof=READ(preflight)
        assert proof["registeredWitness"]==a.PIN(witness)
        assert proof["sameMeshNeutralField"]==a.PIN(field("diagnostic"))
        exact,target,supplement=proof["exactPlanes"],proof["targets"],proof["supplementalRightVas"]
        for row in [*exact.values(),*target.values(),supplement]:
            for name in ("descriptor","source","field"):
                if name in row:
                    item=row[name]
                    assert a.PIN(Path(item["path"]),item["sha256"])==item
        paths=proof["paths"]
        for r in paths["sameSideSeminalAmpullaryJunctions"].values():
            for key in ("source","field"):
                rec=r[key]
                assert a.PIN(Path(rec["path"]),rec["sha256"])==rec
    else:
        exact,target,supplement=sections()
        paths=branch_probe()
    tissue=anatomy()
    heritage=READ(Path(a.RETAINED))
    old=next(r for r in heritage["jobs"] if r["job"]==a.JOB)
    predecessor={k:a.PIN(Path("C:/github/anatomy")/r["path"],r["sha256"]) for k,r in old["files"].items()}
    a.W(F/"native-geometry-readback.json",a.RIGHTS(primary=info,signedField=a.PIN(FIELD),rig=rig(PRIMARY),
        topology=topology,nativeTriangleCrossings=a.PIN(crossing),crossingSource=a.PIN(witness),
        primaryMeshIdenticalToCrossingWitness=True,
        regionalPreflight=a.PIN(preflight) if preflight.exists() else None,exactPlanes=exact,targets=target,supplementalRightVas=supplement,paths=paths,intactTissue=tissue,
        priorIsolatedProstate=predecessor,adaptedGolden=a.PIN(a.GOLD),adaptedBranchedTopologySource=a.PIN(a.BILIARY),
        chartUnits="millimetre authorship converted to mesh metres without regional transforms",
        topologyInterpretation="The connected tubular tissue has six inspected ports. Paired vas run separately to their paired seminal branches and remain distinct until respective separate ostia connect to the common urethral lumen.",
        finiteRims="Urethral ends are located explicitly. Epididymal heads and seminal superior ends have finite teaching cut rims. Testicular rete and full microscopic gland duct structure remain outside scope."))

def view():
    dest=F/"preview"
    if not dest.exists():
        a.N(F,["preview","--asset",PRIMARY,"--out",dest],F/"native-preview.log",timeout=450,gpu=True)
    report=READ(dest/"review-receipt.json")
    assert report["source"]["sha256"]==a.PIN(PRIMARY)["sha256"]
    assert len(report["views"])==3
    for v in report["views"]:a.PIN(dest/v["file"],v["sha256"])

def pack():
    a.T(F/"manifest.q42.yaml",s.HEAD+json.dumps({
        "schema":"yaml-ld-q42/v2","asset_id":a.IRI,"assetId":a.IRI,"strata":{"L0":"Native tissue, walls and locally calibrated signed lumina",
        "L1":"Male urogenital native SKL2 hierarchy","L2":"No elastoplastic tissue or flow mechanics",
        "L3":"Outside scope","L4":"Morphological gross adult teaching tissue","L5":"Outside scope","L6":"L6QuantumPhysics"},
         "clinicalDisposition":"held-pending-qualified-review"},indent=2)+"\n")
    items=[]
    def keep(p,n,k):
        assert p.is_file(),p
        items.append((f"input-{len(items)}",k,n,p))
    keep(PRIMARY,a.LEAF,"10d");keep(FIELD,a.FIELD,"sdfb")
    for role in ROLES:
        keep(source(role),"registered-sources/"+source(role).name,"10d")
        keep(field(role),"registered-sources/"+field(role).name,"sdfb")
    for cat in ("sections","diagnostics","supplemental"):
        for p in sorted((CUT/cat).glob("*.json")):keep(p,cat+"/"+p.name,"json")
    for name in ("element.n3","element.q42",a.SLUG+".q42","element.shex","element.shacl.ttl","authorship.n3",
        "partonomy-rules.n3","species.md","native-geometry-readback.json","semantic-readback.json","manifest.q42.yaml"):
        suffix=Path(name).suffix
        keep(F/name,name if suffix==".q42" else "semantics/"+name,{".shex":"text",".md":"text"}.get(suffix,suffix[1:]))
    for stage in ("primary",*ROLES,"sections"):
        keep(R/stage/"source.vibe","authoring/"+stage+".vibe","vibe")
    for name in ("author.py","semantics.py","mesh_review.py","finish.py"):
        keep(ROOT/name,"authoring/"+name,"text")
    code=s.HEAD.replace("# ","// ")+"let mut asset={files:[\n"+",\n".join(
        f'{{key:"{n}",kind:"{k}",input:"{key}"}}' for key,k,n,p in items)+"]};\n"
    a.T(F/"source.vibe",code)
    cmd=["produce","--profile","files","--quality-profile","production16","--source",F/"source.vibe",
        "--out",F/a.HMC,"--export-dir",F/"export","--present",F/(a.SLUG+".html")]
    for key,k,n,p in items:cmd.extend(("--input",key,k,p))
    a.N(F,cmd,F/"native-package.log",timeout=360)
    for key,k,n,p in items:assert a.PIN(F/"export"/n)["sha256"]==a.PIN(p)["sha256"]

def model():
    fields=[dict(name=n,value=v,claim_basis=b) for n,v,b in
           (("height_or_length_m",.155,"Derived"),("body_mass_kg",None,"Unknown"),("cortical_bmd_g_cm3",None,"Unknown"),
            ("kinematic_solver_regime","Static selected anatomy","ModelAssumption"),("joint_swing_twist_limits",[0,0,0,0],"ModelAssumption"),
            ("musculotendon_actuation_pathways",None,"Unknown"),("multiscale_strata_l0_l6",["L0","L1","L2","L3","L4","L5","L6QuantumPhysics"],"Derived"))]
    a.W(F/"model-parameter-ledger.json",a.RIGHTS(fields=fields))
    d={"subject_class":"HumanAnatomy","asset_10d_path":str(F/"export"/a.LEAF),"fields":fields,
         "data_ttl":(F/"element.n3").read_text(encoding="utf-8"),"shapes_ttl":(F/"element.shacl.ttl").read_text(encoding="utf-8")}
    requests=[dict(jsonrpc="2.0",id=1,method="initialize",params=dict(protocolVersion="2025-03-26",capabilities={},clientInfo=dict(name=a.PRODUCER,version="1"))),
              dict(jsonrpc="2.0",method="notifications/initialized"),
              dict(jsonrpc="2.0",id=2,method="tools/call",params=dict(name="synth_validate_model",arguments=d))]
    env=dict(os.environ,SYNTH_INPUT_ROOT="C:/github",SYNTH_OUTPUT_ROOT=ROOT.as_posix())
    p=subprocess.run([str(SYN),"mcp"],cwd=F,env=env,input="\n".join(map(json.dumps,requests))+"\n",
                     capture_output=True,encoding="utf-8",timeout=150,check=True)
    res=next(x for x in map(json.loads,p.stdout.splitlines()) if x.get("id")==2)
    rep=res["result"]["structuredContent"]
    assert rep["status"]=="pass" and rep["shacl_extension_validation"]["conforms"],rep
    a.W(F/"native-model-validation.json",a.RIGHTS(response=res))

def verify():
    def strict():
        dest=F/"strict";dest.mkdir(exist_ok=True)
        a.N(F,["produce","--reopen",F/a.HMC,"--out",dest/a.HMC,"--export-dir",dest/"export"],F/"native-strict.log",timeout=380)
        assert a.PIN(dest/a.HMC)["sha256"]==a.PIN(F/a.HMC)["sha256"]
    def outputs():
        log=F/"native-output-verification.log"
        a.N(F,["verify-outputs",F/"export"],log,timeout=400)
        assert READ(log)["overall_technical_status"]=="pass"
    with ThreadPoolExecutor(3) as e:list(e.map(lambda f:f(),(strict,outputs,model)))

def handoff():
    g=READ(F/"native-geometry-readback.json")
    files={"leaf":a.PIN(F/"export"/a.LEAF),"field":a.PIN(F/"export"/a.FIELD),
           "bundle":a.PIN(F/a.HMC),"elementVault":a.PIN(F/"element.q42"),"structureVault":a.PIN(F/(a.SLUG+".q42"))}
    images={key:a.PIN(F/"preview"/(name+"-view-assumed.png")) for key,name in
           (("front","front"),("side","side"),("threeQuarter","three-quarter"))}
    strict=a.PIN(F/"strict"/a.HMC)
    scope="Representative male reproductive chart with bilateral solid testes and paired epididymis, ascending/ampullary vasa, seminal vesicular ducts, separate ejaculatory ostia and a shared prostatic urethra. Prostatic tissue, registered regional zones and paired bulbourethral glands remain intact."
    opened="Microscopic testicular ducts, complete histologic and physiologic zonation, seminal secretory arborization, vascular perfusion, excretory flow, clinical calibration and live visitor acceptance remain open. The superior vesicular and epididymal starting rims are finite dissection bounds."
    receipts=[a.PIN(F/n) for n in ("native-geometry-readback.json","semantic-readback.json","native-model-validation.json",
        "native-output-verification.log","native-strict.log","model-parameter-ledger.json")]
    selection=ROOT/"selection.json"
    a.W(selection,a.RIGHTS(rows=[dict(job=a.JOB,assetId=a.IRI,producer=a.PRODUCER,scope=scope,openScope=opened,
         mode="repaired",packageRoot=ROOT.as_posix(),files=files,threeViews=images,strictHmc=strict,reviewEvidence=receipts)]))
    all=[*files.values(),strict,*images.values(),*receipts,a.PIN(selection),a.PIN(F/"source.vibe"),a.PIN(F/"preview/review-receipt.json"),
         g["nativeTriangleCrossings"]]
    if g.get("regionalPreflight"):all.append(g["regionalPreflight"])
    for folder in ("authoring","registered-sources","sections","diagnostics","supplemental","semantics"):
        all.extend(a.PIN(p) for p in (F/"export"/folder).rglob("*") if p.is_file())
    out=ROOT/"producer-handoff.json"
    a.W(out,a.RIGHTS(assetId=a.IRI,job=a.JOB,producer=a.PRODUCER,memberKey="outputs/"+a.LEAF,sourceMemberKey="outputs/"+a.LEAF,
         indexedFiles=files,hmc=files["bundle"],strictHmc=strict,reopenMatch=True,reviewedScope=[scope],openScope=[opened],
         primary10D=g["primary"],cavityIriGate=dict(passConfirmed=True,targets=g["targets"],rig=g["rig"]),
         exactPlaneReviews=g["exactPlanes"],morphologyCompanions={key:{"member":row["member"],"plane":row["plane"],
              "rule":"9a / 9d","reason":"The exact longitudinal anatomy view covers multiple ducts. A registered transverse plane isolates the measured native conduit."}
              for key,row in g["targets"].items()},artifacts=list({p["path"]:p for p in all}.values())))
    print(a.PIN(out),a.PIN(selection),flush=True)

if __name__=="__main__":
    modes={"qa":qa,"view":view,"pack":pack,"verify":verify,"handoff":handoff}
    for mode in sys.argv[1:]:modes[mode]()
