"""Interactive 3D HTML viewer (3Dmol.js)."""
import json, re


def viewer3d(path, atoms, X, res, g1, g2, out):
    """Interactive 3Dmol.js page: rotate/zoom, hover residue labels, H-bonds as dashed cylinders."""
    pdb = "".join(l for l in open(path) if l.startswith(("ATOM","HETATM","TER")))
    pdb = pdb.split("ENDMDL")[0]
    key = {(a["ch"], a["num"], a["name"]): i for i, a in enumerate(atoms)}
    def xyz(lab, an):
        c, rest = lab.split(":"); n = int(re.search(r"-?\d+", rest).group()); return X[0][key[(c, n, an)]].tolist()
    bonds = [dict(a=xyz(k[0],k[1]), b=xyz(k[2],k[3]), d=res["hbd"][k]) for k in res["hb"]]
    iface = sorted({(k[0].split(":")[0], int(re.search(r"-?\d+", k[0]).group())) for k in res["ct"]} | {(k[1].split(":")[0], int(re.search(r"-?\d+", k[1]).group())) for k in res["ct"]})
    html = f"""<!doctype html><html><head><meta charset="utf-8"><title>Interface 3D</title>
<script src="https://3Dmol.org/build/3Dmol-min.js"></script></head><body style="margin:0">
<div id="v" style="width:100vw;height:100vh"></div><script>
const pdb={json.dumps(pdb)}, bonds={json.dumps(bonds)}, iface={json.dumps(iface)};
const g1={json.dumps(list(g1))}, g2={json.dumps(list(g2))};
let v=$3Dmol.createViewer("v",{{backgroundColor:"white"}}); v.addModel(pdb,"pdb");
v.setStyle({{}},{{cartoon:{{color:"lightgrey",opacity:.8}}}});
g1.forEach((c,i)=>v.setStyle({{chain:c}},{{cartoon:{{color:i?"orange":"steelblue"}}}}));
g2.forEach(c=>v.setStyle({{chain:c}},{{cartoon:{{color:"seagreen"}}}}));
iface.forEach(([c,n])=>{{v.addStyle({{chain:c,resi:n}},{{stick:{{radius:.15,colorscheme:"Jmol"}}}});
 v.setHoverable({{chain:c,resi:n}},true,(a)=>{{v.addLabel(a.resn+a.resi+":"+a.chain,{{position:a,backgroundColor:"black",fontColor:"white",fontSize:12}})}},()=>v.removeAllLabels());}});
bonds.forEach(b=>{{v.addCylinder({{start:{{x:b.a[0],y:b.a[1],z:b.a[2]}},end:{{x:b.b[0],y:b.b[1],z:b.b[2]}},radius:.07,color:"limegreen",dashed:true,fromCap:1,toCap:1}});
 v.addLabel(b.d.toFixed(2),{{position:{{x:(b.a[0]+b.b[0])/2,y:(b.a[1]+b.b[1])/2,z:(b.a[2]+b.b[2])/2}},fontSize:11,backgroundOpacity:.6}});}});
v.zoomTo({{resi:iface.map(x=>x[1])}}); v.render();
</script></body></html>"""
    open(out+"_3D.html","w").write(html)

