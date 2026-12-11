# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Native N3 corpus and executable male chart semantic controls."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import author as a

V="urn:qualia:anatomy:medical-atlas:male-tract-vocabulary:"
D="http://purl.org/dc/terms/"
L="http://www.w3.org/2000/01/rdf-schema#label"
FMA="http://purl.org/sig/ont/fma/fma"
UB="http://purl.obolibrary.org/obo/UBERON_"
ONTO=Path("C:/github/ontology/biomedical")
HEAD="# Copyright (c) 2026 Timothy Charles Holborn\n# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/\n"
RIGHTS={D+"creator":("Timothy Charles Holborn",False),
        D+"rights":("Copyright (c) 2026 Timothy Charles Holborn",False),
        D+"license":("https://creativecommons.org/licenses/by-nc-nd/4.0/",True)}
FMA_ROWS={"testis":("7210","Testis"),"epididymis":("18255","Epididymis"),
          "seminal-vesicle":("19386","Seminal vesicle"),"ejaculatory-duct":("19325","Ejaculatory duct"),
          "prostate":("9600","Prostate"),"prostatic-urethra":("19673","Prostatic urethra"),
          "tunica-albuginea":("19843","Tunica albuginea of testis"),"mediastinum-testis":("19812","Mediastinum of testis"),
          "verumontanum":("19719","Seminal colliculus"),"bulbourethral-gland":("9599","Bulbo-urethral gland")}
UB_ROWS={"testis":("0000473","testis"),"epididymis":("0001301","epididymis"),
         "seminal-vesicle":("0000998","seminal vesicle"),"ejaculatory-duct":("0000999","ejaculatory duct"),
         "prostate":("0002367","prostate gland"),"prostatic-urethra":("0001335","prostatic urethra")}
REFS={"zonal":"https://onlinelibrary.wiley.com/doi/abs/10.1002/pros.2990020105",
      "ductJunction":"https://www.sciencedirect.com/science/article/pii/S0022534701661500",
      "humanHistology":"https://pmc.ncbi.nlm.nih.gov/articles/PMC6411034/",
      "ostia":"https://pubmed.ncbi.nlm.nih.gov/24873160/"}
def named(key):return a.IRI+"#"+key
def q(vault,query,limit=150):
    return json.loads(a.N(a.READY,["sparql","--vault",vault,"--query",query,"--limit",limit]).stdout)["bindings"]

def expected_joins():
    joins=[]
    for side in ("left","right"):
        joins.extend([(named(u+"-"+side),named(v+"-"+side)) for u,v in
             (("epididymis-head","epididymis-body"),("epididymis-body","epididymis-tail"),
              ("epididymis-tail","ascending-vas"),("ascending-vas","ampullary-vas"),
              ("ampullary-vas","ejaculatory-duct"),("seminal-vesicle","ejaculatory-duct"),
              ("ejaculatory-duct","verumontanum-ostium"))])
        joins.append((named("verumontanum-ostium-"+side),named("prostatic-urethra")))
    return set(joins)

def graph():
    triples=set()
    def add(s,p,o,iri=False):
        object="<"+o+">" if iri else json.dumps(str(o),ensure_ascii=False)
        triples.add((s,p if p.startswith("http") else V+p,object))
    for p,(o,iri) in RIGHTS.items():add(a.IRI,p,o,iri)
    for label,url in REFS.items():add(a.IRI,"evidenceBasis",url,True)
    add(a.IRI,"releaseState","synthetic-teaching-engineering")
    add(a.IRI,"clinicalStatus","held-pending-qualified-review")
    add(a.IRI,"registration","Shared adult male teaching chart with X toward anatomical left, Y cranial and Z anterior. Geometry units metres.")
    for role,text in ((a.URO,"True prostatic urethra, terminal ejaculatory ostia and each seminal branch within a common anatomical outflow topology."),
                      (a.SPERM,"Bilateral native spermatic duct walls, with left local axial pick. The paths stay separate until they reach the prostatic urethra through their own ejaculatory outlet.")):
        add(a.IRI,"hasCavity",role,True)
        add(role,L,text)
        add(role,"scope","True anatomical conduit. Open ends reflect the anatomical exit or explicitly documented finite dissection boundary.")
    for k,parent in a.RIG_ROWS:
        iri=named(k)
        add(a.IRI,"hasRigNode",iri,True)
        if parent:add(iri,"rigParent",named(parent),True)
        if k in a.ZONES:
            add(iri,"nativeAnchorM",",".join(map(str,a.ZONES[k])))
            add(iri,"tissueScope","Metric teaching location in intact prostate inside the continuous tissue mesh.")
        if k.startswith(("testis-","tunica-albuginea-","mediastinum-testis-")):
            add(iri,"retainedSolidTissue","Testicular parenchyma stays filled. Fibrous capsule and posterior mediastinum remain tissue anatomy.")
        for side in ("left","right"):
            ending="-"+side
            if not k.endswith(ending):continue
            base=k.removesuffix(ending)
            reference="epididymis" if base.startswith("epididymis-") else base
            if reference in FMA_ROWS:add(iri,"anatomicalCorrespondence",FMA+FMA_ROWS[reference][0],True)
            if reference in UB_ROWS:add(iri,"anatomicalCorrespondence",UB+UB_ROWS[reference][0],True)
            if base in ("tunica-albuginea","mediastinum-testis"):
                add(iri,"tissuePartOf",named("testis-"+side),True)
            if base=="ejaculatory-duct":
                add(iri,"opensAt",named("verumontanum-ostium-"+side),True)
    for n,(stage,plane) in a.PICKS.items():
        iri=named(n);target=a.URO if stage=="prostate" else a.SPERM
        add(a.IRI,"hasSection",iri,True);add(iri,"selects",target,True)
        add(iri,"plane",",".join(map(str,plane)))
    for n,plane in a.EXACT.items():
        iri=named(n)
        add(a.IRI,"hasSection",iri,True);add(iri,"role","Exact tissue and morphology control")
        add(iri,"plane",",".join(map(str,plane)))
    extra=named(a.RIGHT_VAS_SECTION)
    add(a.IRI,"hasSupplementalSection",extra,True)
    add(extra,"selects",a.SPERM,True)
    add(extra,"plane",",".join(map(str,a.RIGHT_VAS_PLANE)))
    for u,v in expected_joins():add(u,"continuesTo",v,True)
    for p,(id,label) in FMA_ROWS.items():
        add(named(p),"anatomicalCorrespondence",FMA+id,True)
        add(named(p),L,label)
    for p,(id,label) in UB_ROWS.items():
        add(named(p),"anatomicalCorrespondence",UB+id,True)
    return sorted(triples)

def build():
    a.READY.mkdir(exist_ok=True)
    root=a.READY
    all=graph()
    content=HEAD+"".join(f"<{s}> <{p}> {o} .\n" for s,p,o in all)
    a.T(root/"element.n3",content)
    a.T(root/"authorship.n3",HEAD+"".join(f"<{a.IRI}> <{p}> "+(f"<{o}>" if i else json.dumps(o))+" .\n" for p,(o,i) in RIGHTS.items()))
    a.T(root/"element.shacl.ttl",HEAD+f'''@prefix sh: <http://www.w3.org/ns/shacl#> .
@prefix mr: <{V}> .
mr:MaleTract a sh:NodeShape ; sh:targetNode <{a.IRI}> ;
 sh:property [ sh:path mr:hasCavity ; sh:minCount 2 ; sh:maxCount 2 ; sh:nodeKind sh:IRI ] ;
 sh:property [ sh:path mr:hasSection ; sh:minCount 5 ; sh:maxCount 5 ] ;
 sh:property [ sh:path mr:hasRigNode ; sh:minCount {len(a.RIG_ROWS)} ; sh:maxCount {len(a.RIG_ROWS)} ] .
''')
    a.T(root/"element.shex",HEAD+f'''PREFIX mr: <{V}>
<MaleTract> {{ mr:hasCavity IRI {{2}} ; mr:hasSection IRI {{5}} ; mr:hasRigNode IRI {{{len(a.RIG_ROWS)}}} }}
''')
    a.T(root/"partonomy-rules.n3",HEAD+f'''@prefix mr: <{V}> .
{{ ?a mr:continuesTo ?b . ?b mr:continuesTo ?c . }} => {{ ?a mr:routeContinuesTo ?c . }} .
''')
    a.T(root/"species.md",HEAD+"# Homo sapiens\n\nSynthetic male reproductive teaching chart with intact testis and zonal prostate tissue, separate bilateral spermatic ducts and separately registered sectional windows.\n")
    def compile(p):
        a.N(root,["compile","--source",root/"element.n3","--out",p,"--format","n3"],root/(p.stem+"-compile.log"),timeout=160)
    vaults=[root/"element.q42",root/(a.SLUG+".q42")]
    with ThreadPoolExecutor(2) as ex:list(ex.map(compile,vaults))
    out=[]
    for p in vaults:
        proof={}
        for pred,count in (("hasCavity",2),("hasSection",5),("hasSupplementalSection",1),("hasRigNode",len(a.RIG_ROWS))):
            ask=f"SELECT ?object WHERE {{ <{a.IRI}> <{V+pred}> ?object . }}"
            actual={b["?object"] for b in q(p,ask)}
            expected={o[1:-1] for s,k,o in all if s==a.IRI and k==V+pred}
            assert actual==expected and len(actual)==count
            proof[pred]={"query":ask,"bindings":sorted(actual)}
        for pred,(value,_) in RIGHTS.items():
            ask=f"SELECT ?object WHERE {{ <{a.IRI}> <{pred}> ?object . }}"
            assert [b["?object"] for b in q(p,ask)]==[value]
            proof[pred]=value
        ask=f"SELECT ?u ?v WHERE {{ ?u <{V}continuesTo> ?v . }}"
        actual={(b["?u"],b["?v"]) for b in q(p,ask)}
        assert actual==expected_joins()
        proof["anatomicalJunctions"]={"query":ask,"pairs":sorted(actual)}
        out.append(dict(vault=a.PIN(p),checks=proof))
    terms=[]
    for kind,ns,roster in (("fma",FMA,FMA_ROWS),("uberon",UB,UB_ROWS)):
        path=ONTO/kind/(kind+".q42")
        for key,(id,name) in roster.items():
            ask=f"SELECT ?p ?v WHERE {{ <{ns+id}> ?p ?v . }}"
            labels={b["?v"] for b in q(path,ask,250) if b["?p"].endswith(("label","preferred_name"))}
            assert name in labels,(name,labels)
            terms.append(dict(term=ns+id,queriedLabel=name,readback=sorted(labels),ontology=a.PIN(path),query=ask))
    def conform(cavities,joins):
        return cavities=={a.URO,a.SPERM} and joins==expected_joins()
    assert conform({a.URO,a.SPERM},actual)
    assert not conform({a.URO,a.SPERM,named("fake-gland-chamber")},actual)
    assert not conform({a.URO,a.SPERM},actual|{(named("epididymis-tail-left"),named("ampullary-vas-right"))})
    route=dict(actual)
    for side in ("left","right"):
        n=named("epididymis-head-"+side)
        reached=set()
        while n in route:
            n=route[n]
            assert n not in reached
            reached.add(n)
        assert n==named("prostatic-urethra") and named("verumontanum-ostium-"+side) in reached
    a.W(root/"semantic-readback.json",a.RIGHTS(compiledVaults=out,terms=terms,negativeShapeTests={
         "inventedGlandCavityRejected":True,"oppositeSideDuctFusionRejected":True},
         ruleWalk="Both side-specific routes independently reach the shared urethra through their own ostium.",literature=REFS))

if __name__=="__main__":build()
