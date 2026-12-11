# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native Wave59 B-derived tract profiles, actual annular lumina and licensed release coordinates."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from math import atan2,cos,dist,exp,sin,pi,tau,sqrt
import json,runpy,sys
ROOT=Path(__file__).resolve().parent
BASE=Path("C:/github/synth/production")
GOLD=BASE/"anatomy-wave59/dig-enteric-wall-r2/author.py"
BILIARY=BASE/"anatomy-wave65/var-biliary-pancreatic-r2/author.py"
B=runpy.run_path(str(BILIARY))
A=runpy.run_path(str(BASE/"anatomy-wave68/found-ledger-ids-r2/author.py"))
A["native"].__globals__["HERE"]=ROOT
N=A["native"]; PIN=A["pin"]; W=A["write_json"]; T=A["write_text"]; RIGHTS=A["licensed"]
JOB="REPRO-MALE"
PRODUCER="w74-p7-repro-male-testes-epididymis-prostate"
SLUG="male-bilateral-testes-epididymis-ductus-deferens-seminal-vesicles-zonal-prostate-and-bulbourethral-glands-skl2"
IRI="urn:qualia:anatomy:medical-atlas:reproductive:adult-reference:"+SLUG+":r2"
URO=IRI+"#prostatic-ejaculatory-seminal-urogenital-lumen"
SPERM=IRI+"#epididymal-vas-deferens-spermatic-duct-lumen"
WALL=IRI+"#male-reproductive-tissue-wall"
NEUTRAL=IRI+"#unassigned-section-positive-region"
RIG=IRI+"#male-urogenital-rig"
READY=ROOT/"canonical"
LEAF=SLUG+".10d"; FIELD=SLUG+".sdfb"; HMC=SLUG+".hmc"
HEADER=['// Copyright (c) 2026 Timothy Charles Holborn',
        '// CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/',
        'requires [capability("capability.invoke")];']
ARCS=tuple(tau*i/48 for i in range(48))
RETAINED="C:/github/anatomy/working/medical-atlas/production-wave-72/active-release.json"
ZONES={
 "peripheral-zone":[0,0,-.012],
 "central-zone-left":[-.007,.011,-.010],
 "central-zone-right":[.007,.011,-.010],
 "transition-zone-left":[-.008,.002,.005],
 "transition-zone-right":[.008,.002,.005],
 "anterior-fibromuscular-stroma":[0,.004,.011]}
BENCHMARKS={
 "right-verumontanum-ostium":[-.0014,-.003,.0026],
 "left-verumontanum-ostium":[.0014,.003,.0026],
 "urethral-upper-rim":[0,.022,.005],"urethral-apical-rim":[0,-.022,.004],
 "right-ejaculatory-basal":[-.007,.022,-.009],"left-ejaculatory-basal":[.007,.022,-.009]}
EXACT={
 "midsagittal-prostatic-urethra-ejaculatory-duct":[1,0,0,0],
 "coronal-testes-epididymis-seminal-vesicles":[0,0,1,.006],
 "axial-zonal-prostate-verumontanum":[0,1,0,0]}
PICKS={
 "axial-zonal-prostate-verumontanum-distal-urethral-cross-section":("prostate",[0,1,0,.010]),
 "coronal-testes-epididymis-seminal-vesicles-transverse-left-vas":("vas",[0,1,0,.050])}

RIGHT_VAS_SECTION="coronal-testes-epididymis-seminal-vesicles-transverse-right-vas"
RIGHT_VAS_PLANE=[0,1,0,.050]

def inv(var,op,arguments):
    return f'let {var}=capability.invoke("hypermedia.{op}",{arguments});'

def slab(name,rings,inner=False,cap=False):
    ordered=[list(reversed(r)) for r in rings] if not inner else rings
    metres=[[[round(x*.001,9) for x in p] for p in r] for r in ordered]
    return inv(name,"manifold.loft",'{sections:'+json.dumps(metres,separators=(",",":"))+',interpolation:"linear",samples:2,caps:'+
        ("true" if cap else "false")+"}")

def assembly(name,parts):
    return inv(name,"manifold.sweep_assembly_profile",'{title:"'+name+'",parts:['+
       ",".join(f'{{key:"{p}",mesh:{p}}}' for p in parts)+"]}")

def circle(x,y,z,rx,rz=None,ang=ARCS,fold=0):
    rz=rx if rz is None else rz
    return [(x+rx*cos(q),y,z-rz*sin(q)+fold*max(0,sin(q))**12) for q in ang]

def linear(p,q,n):
    return [tuple(u+(v-u)*i/n for u,v in zip(p,q)) for i in range(n)]
def angles(r,x,z,rx=1,rz=1):
    return [atan2((z-p[2])/rz,(p[0]-x)/rx) for p in r]

def align(ref,target,c0,c1):
    def dirs(r,center):
        return [atan2(center[1]-p[2],p[0]-center[0]) for p in r]
    p=dirs(ref,c0); q=dirs(target,c1)
    n=len(target)
    k=min(range(n),key=lambda j:sum(1-cos(p[i]-q[(i+j)%n]) for i in range(n)))
    return target[k:]+target[:k]

def cap_regions(y=22):
    def arc(a,b,n):
        return [(19*cos(a+(b-a)*i/n),y,-2-15*sin(a+(b-a)*i/n)) for i in range(n)]
    right=(19,y,-2); left=(-19,y,-2); center=(0,y,-2); post=(0,y,-17)
    R=arc(0,pi/2,12);L=arc(pi/2,pi,12);F=arc(pi,tau,24)
    return R+L+F, {
     "u":F+linear(right,center,12)+linear(center,left,12),
     "left":L+linear(left,center,12)+linear(center,post,24),
     "right":R+linear(post,center,24)+linear(center,right,12)}

def prostate(rows):
    final,regions=cap_regions()
    smooth=[(-22,4,7.5,8.0),(-18,3,10,10),(-12,2,18,13),(-4,.2,23,17),
            (3,-1,25,18),(11,-2,24,17),(17,-2,22,16)]
    outer=[circle(0,y,z,rx,rz) for y,z,rx,rz in smooth]
    rows.append(slab("prostate_stroma_surface",outer+[final]))
    # Two non-coincident junctions. Each joins a separate ejaculatory channel to the same urethra.
    j0,lo0,u0=B["fork"](-3,-.25,4,3.2,3.45,3.45)
    j1,u1,ro1=B["fork"](3,.25,4,3.5,3.15,3.35)
    aj0=angles(j0,-.25,4)
    initial=[circle(0,-22,4,3.0,2.7,aj0),circle(0,-16,4,3.3,3.0,aj0),
             circle(0,-10,4.2,3.35,3.12,aj0),circle(0,-6,4.3,3.45,3.25,aj0,.62)]
    rows.append(slab("distal_urethra_inner",initial+[j0],True))
    apical=align(outer[0],initial[0],(0,4),(0,4))
    rows.append(slab("prostatic_apical_urethral_rim",[apical,outer[0]]))
    main_ang=angles(u0,1.10,4)
    amid=circle(.65,.1,5.5,2.45,2.65,main_ang,.65)
    j1=align(amid,j1,(.65,5.5),(.25,4))
    rows.append(slab("verumontanum_urethral_bridge",[u0,amid,j1],True))
    terminal={}
    for name,boundary in regions.items():
        x0,z0=(0,5) if name=="u" else (-7 if name=="left" else 7,-9)
        r=2.8 if name=="u" else 2.05
        q=angles(boundary,x0,z0)
        inner=circle(x0,22,z0,r,r,q)
        outerport=circle(x0,22,z0,r+1.65,r+1.65,q) if name!="u" else inner
        rows.append(slab("prostatic_basal_"+name+"_tissue",[boundary,outerport]))
        terminal[name]=(inner,outerport)
    ura=u1
    q=angles(ura,-1.0,4)
    curve=[ura,circle(-.4,7,5.7,2.55,2.75,q),circle(0,14,5,2.80,2.90,q)]
    end=align(curve[-1],terminal["u"][0],(0,5),(0,5))
    rows.append(slab("proximal_urethra_inner",curve+[end],True))
    for name,origin,side,y0 in (("left",lo0,-1,-3),("right",ro1,1,3)):
        q=angles(origin,side*1.25,4)
        st=[(side*2.75,y0+2.0,.15,1.15),(side*3.45,y0+4.3,-2.5,1.35),
            (side*4.2,y0+6.2,-3.0,1.65),(side*5.7,15,-7,1.73),(side*6.7,19,-8.6,1.90)]
        curve=[origin]+[circle(x,y,z,r,r,q) for x,y,z,r in st]
        inn=align(curve[-1],terminal[name][0],(side*6.7,-8.6),(side*7,-9))
        rows.append(slab(name+"_intraprostatic_ejaculatory_inner",curve+[inn],True))
        terminal[name]=(inn,terminal[name][1])
    return terminal

def normalize(v):
    n=sqrt(sum(x*x for x in v))
    return tuple(x/n for x in v)
def cross(x,y):
    return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])

def tract_rings(points,radii,outer):
    rings=[]
    ref=(0,0,1)
    for i,(point,r) in enumerate(zip(points,radii)):
        before=points[max(0,i-1)];after=points[min(len(points)-1,i+1)]
        dy=normalize(tuple(v-u for u,v in zip(before,after)))
        nx=normalize(cross(dy,ref))
        nz=cross(nx,dy)
        q=r+(1.85 if i<17 else 1.38) if outer else r
        rings.append([tuple(c+q*(s*cos(t)-z*sin(t)) for c,s,z in zip(point,nx,nz)) for t in ARCS])
    return rings

def paired_path(sign):
    points=[];radii=[]
    for i in range(23):
        u=i/22
        x=sign*(34.2+1.8*u+.7*sin(tau*2*u))
        y=-48-33*u
        z=-14.2-1.5*sin(tau*2*u)
        points.append((x,y,z));radii.append(2.10-.70*u+.26*exp(-((u-.89)/.13)**2))
    for i in range(1,10):
        t=pi*i/9
        points.append((sign*(41-5*cos(t)),-81-5*sin(t),-14.2+1.1*i/9))
        radii.append(1.40)
    for x,y,z,r in [(46,-75,-12,1.42),(46,-67,-9,1.43),(46,-56,-6,1.46),(44,-41,-3,1.48),
      (42,-23,-3,1.5),(40,-4,-3,1.55),(38,15,-4,1.62),(35,32,-1,1.68),(31,43,5,1.78),
      (25,50,8,1.87),(19,51,6,2.06),(13,49,3,2.11),(8.5,46,-1,2.18),(6.1,43,-6.4,2.22),
      (5.7,41,-9,2.23)]:
        points.append((x*sign,y,z));radii.append(r)
    return points,radii

def side_path(rows,side,label,terminal,upper_only=False):
    record={}
    # Intraprostatic ejaculatory channel and external vas/vesicle junction.
    for inner in (False,True):
        tag="in" if inner else "out"
        x=side*9.8
        base_y=30.0 if inner else 31.9
        root,l,r=B["fork"](base_y,x,-10.2,2.85 if inner else 5.65,2.85 if inner else 5.65,2.45 if inner else 4.65)
        ring0=terminal[0 if inner else 1]
        q=angles(root,x,-10.2)
        port=align(root,ring0,(x,-10.2),(side*7,-9))
        upper=circle(side*8.7,26,-9.75,2.21 if inner else 4.40,2.25 if inner else 4.4,q)
        rows.append(slab(label+"_ejaculatory_stem_"+tag,[port,upper,root],inner))
        v,s=(l,r) if side>0 else (r,l)
        vq=angles(v,side*(8.5 if inner else 7.4),-10.2)
        sq=angles(s,side*(11.1 if inner else 12.0),-10.2)
        vr=circle(side*5.7,39,-11.6,2.18 if inner else 3.99,2.25 if inner else 4.05,vq)
        if inner:
            via=[circle(side*7.0,32.4,-10.35,1.85,1.93,vq),circle(side*5.8,35.9,-11.4,2.07,2.15,vq)]
        else:
            via=[circle(side*6.0,34.5,-11.4,4.06,4.1,vq)]
        rows.append(slab(label+"_ampulla_to_ejaculatory_"+tag,[v,*via,vr],inner))
        record["vas",inner]=vr
        st=[(15.7,37,-15.15,2.95),(18.5,41,-17,4.1),(20.5,45,-18,4.9),(20.9,48,-20.5,4.6),
            (24.7,52,-20.8,5.15),(25.6,55,-18.7,4.45),(29.4,59,-20.2,4.45),(31.4,62,-22,3.25),
            (32,65,-22.5,2.35)]
        if inner:
            st=[(12.6,32.1,-11.5,2.15),(14.5,34.4,-13.2,2.65),*st]
        else:
            st=[(15,34.5,-13.9,2.72),*st]
        pts=[s]
        for i,(xx,yy,zz,rr) in enumerate(st):
            pts.append(circle(side*xx,yy,zz,rr if inner else rr+2.1,rr*.78 if inner else rr*.88+1.8,sq,0.45 if inner else 0))
        # A finite proximal sac inspection rim is retained; the native lumen stays intra-vesicular along its approach.
        rows.append(slab(label+"_seminal_vesicle_"+tag,pts,inner))
        record["seminal",inner]=pts[-1]
    rows.append(slab(label+"_seminal_superior_tissue_rim",[record["seminal",False],record["seminal",True]]))
    if upper_only:
        rows.append(slab(label+"_registered_basal_stem_cut_rim",[terminal[0],terminal[1]]))
        rows.append(slab(label+"_registered_ampulla_cut_rim",[record["vas",False],record["vas",True]]))
        return
    points,radii=paired_path(side)
    for inner in (False,True):
        rr=record["vas",inner]
        body=tract_rings(points,radii,not inner)
        body=body+[align(body[-1],list(reversed(rr)),(side*5.7,-9),(side*5.7,-11.6))]
        rows.append(slab(label+"_epididymis_ascending_vas_"+("in" if inner else "out"),body,inner))
        record["epid",inner]=body[0]
    rows.append(slab(label+"_epididymal_head_tissue_rim",[record["epid",True],record["epid",False]]))

def lobulated_solid(name,x,y,z,axes,testis=False):
    rings=[]
    for i in range(17):
        h=(i/16*2-1)*.996
        ring=[]
        for theta in ARCS:
            r=sqrt(1-h*h)
            mod=1+.08*cos(3*theta+.3)*(1-h*h)
            if testis:mod+=.078*cos(theta)*sin(pi*h)
            ring.append((x+axes[0]*r*cos(theta)*mod,y+h*axes[1],z-axes[2]*r*sin(theta)*mod-
                         (1.55*max(0,sin(theta))**7*(1-h*h) if testis else 0)))
        rings.append(ring)
    return slab(name,rings,False,True)

def row_names(rows):
    return [r.split()[1].split("=")[0] for r in rows]

def gross(kind):
    rows=[]
    terminal=prostate(rows)
    if kind=="prostate":
        # Crop exact basal ducts in the same chart only at y=22, revealing native terminal rims while preserving the prostate.
        for k in ("left","right"):
            inn,out=terminal[k]
            rows.append(slab(k+"_registered_basal_crop_rim",[out,inn]))
        return rows
    for side,label in ((1,"left"),(-1,"right")):
        # X positive refers anatomical left.
        branch="right" if side>0 else "left"
        side_path(rows,side,label,terminal[branch])
        rows.append(lobulated_solid(label+"_solid_testis_tunica",side*24.1,-66,5.35,(13.25,23.4,10.9),True))
        rows.append(lobulated_solid(label+"_bulbourethral_gland",side*9.3,-27.6,-.6,(3.3,4.25,3.1)))
    return rows

RIG_ROWS=[
 ("male-urogenital-rig",None),("prostate","male-urogenital-rig"),
 ("prostatic-urethra","prostate"),("verumontanum","prostatic-urethra"),
 ("bulbourethral-gland-left","male-urogenital-rig"),("bulbourethral-gland-right","male-urogenital-rig"),
 *[(k,"prostate") for k in ZONES],
 *[(part+"-"+side,"male-urogenital-rig") for side in ("left","right") for part in
   ("testis","tunica-albuginea","mediastinum-testis","epididymis-head","epididymis-body","epididymis-tail","ascending-vas",
    "ampullary-vas","seminal-vesicle","ejaculatory-duct","verumontanum-ostium")],
 (URO.split("#")[1],"prostate"),(SPERM.split("#")[1],"male-urogenital-rig")]
def rig():
    joints=[];index={}
    for key,parent in RIG_ROWS:
        pr=",parent:"+str(index[parent]) if parent else ""
        index[key]=len(joints)
        joints.append('{iri:"'+IRI+"#"+key+'"'+pr+
          ',swing_twist_rad:[0,0,0,0],solver_regime:0,epistemic_tier:6,observation_method:0,confidence_q8:146,flags:0,provenance_assertion_idx:0}')
    return inv("rigged","kinetics.compile_skl2_rig","{source:sealed.asset,joints:["+",".join(joints)+"]}")

def vas_window(side=1):
    pts,radii=paired_path(side)
    outer=tract_rings(pts,radii,True)[32:37]
    inner=tract_rings(pts,radii,False)[32:37]
    return [slab("left_ascending_vas_window_outer",outer),slab("left_ascending_vas_window_inner",inner,True),
            slab("left_vas_window_caudad_rim",[inner[0],outer[0]]),slab("left_vas_window_cranial_rim",[outer[-1],inner[-1]])]

def produce(kind):
    if kind.startswith("junction-"):
        ss=1 if kind=="junction-left" else -1
        rows=[]
        ports=prostate([])
        side_path(rows,ss,kind.replace("-","_"),ports["right" if ss==1 else "left"],upper_only=True)
    else:
        rows=vas_window(1 if kind=="vas" else -1) if kind in ("vas","vas-right") else gross("prostate" if kind=="prostate" else "whole")
    rows.append(assembly("chart",row_names(rows)))
    if kind=="witness":
        rows.append(inv("witness","manifold.compile_10d",'{mesh:chart.mesh,entity_iri:"'+IRI+'"}'))
        entries={"geometry-witness.10d":"witness"}
    elif kind=="primary":
        A["seal_mesh"](rows,"sealed","chart.mesh",IRI,WALL,URO,56)
        rows.append(rig())
        entries={LEAF:"rigged.container_10d",FIELD:"sealed.field"}
    else:
        target=URO if kind.startswith("junction-") else {"prostate":URO,"vas":SPERM,"vas-right":SPERM,"diagnostic":NEUTRAL}[kind]
        refine=[[ -.006,-.015,-.003],[.006,.012,.010]] if kind=="prostate" else None
        A["seal_mesh"](rows,"sealed","chart.mesh",IRI+"#"+kind+"-source",WALL,target,48,refine)
        entries={kind+".10d":"sealed.asset",kind+".sdfb":"sealed.field"}
    return A["run_native_source"](ROOT/"repair-native"/kind,A["file_bank"](HEADER+rows,entries))

def cuts():
    rows=HEADER.copy(); inputs=[]
    for kind in ("prostate","vas","vas-right","diagnostic"):
        file=LEAF if kind=="primary" else kind+".10d"
        inputs.append((kind,"10d",ROOT/"repair-native"/kind/"export"/file))
    entries={}
    for i,(name,(source,plane)) in enumerate([*PICKS.items(),*((n,("diagnostic",p)) for n,p in EXACT.items())]):
        var="cut_"+str(i)
        A["cut"](rows,var,json.dumps(source),plane)
        entries[("sections/" if name in PICKS else "diagnostics/")+name+".json"]=var+".descriptor"
    A["cut"](rows,"right_vas_cut",json.dumps("vas-right"),RIGHT_VAS_PLANE)
    entries["supplemental/"+RIGHT_VAS_SECTION+".json"]="right_vas_cut.descriptor"
    folder=ROOT/"repair-native/sections"
    export=folder/"export"
    if export.exists():
        expected={k:{"plane":p,"path":dict((key,path) for key,_,path in inputs)[role], "folder":"sections"}
                  for k,(role,p) in PICKS.items()}
        expected.update({k:{"plane":p,"path":dict((key,path) for key,_,path in inputs)["diagnostic"],"folder":"diagnostics"} for k,p in EXACT.items()})
        expected[RIGHT_VAS_SECTION]={"plane":RIGHT_VAS_PLANE,"path":dict((key,path) for key,_,path in inputs)["vas-right"],"folder":"supplemental"}
        for name,item in expected.items():
            desc=json.loads((export/item["folder"]/(name+".json")).read_text(encoding="utf-8"))
            assert desc["plane_abcd"]==item["plane"] and desc["source_sha256"]==PIN(item["path"])["sha256"]
        return export
    return A["run_native_source"](folder,A["file_bank"](rows,entries),inputs)

if __name__=="__main__":
    if sys.argv[1:]==["--cuts"]:print(cuts(),flush=True)
    else:
        with ThreadPoolExecutor(5) as workers:
            for result in workers.map(produce,sys.argv[1:] or ["witness","primary","prostate","vas","diagnostic"]):print(result,flush=True)
