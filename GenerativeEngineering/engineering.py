# SPDX-License-Identifier: MIT OR Apache-2.0
import FreeCAD as A, FreeCADGui as G, Part, json, threading, queue
from PySide import QtCore, QtGui
import freecad_bridge, Mesh, tempfile, os

def create():
    doc=A.ActiveDocument or A.newDocument()
    selection=G.Selection.getSelection()
    obj=doc.addObject("App::FeaturePython","Optimization")
    for k,v in dict(Nx=24,Ny=8,Nz=1,Iterations=80,Volume=0.45,Radius=1.6,Penalty=3.,Beta=0.,Young=2000.,Poisson=0.32,Force=A.Vector(0,-1,0),Domain=selection[0] if selection else None,Keep=[],Exclude=[],Config="",Result="",Region=None,Pitch=5.,StrutRadius=.8,Step=.25,Field="density",Lattice="None").items():
        t=dict(int="Integer",float="Float",str="String",list="LinkList").get(type(v).__name__,"Vector" if k=="Force" else "Link")
        if k in ("Field","Lattice"):
            t="Enumeration"
            v=["density","stress","displacement"] if k=="Field" else ["None","Gyroid","Schwarz","Octet","Honeycomb","Diamond"]
        obj.addProperty("App::Property"+t,k,"Design")
        setattr(obj,k,v)
    for k in ["Support","Loaded"]:
        obj.addProperty("App::PropertyLinkSub",k,"Design")
    G.Selection.clearSelection()
    G.Selection.addSelection(obj)
    return obj

def config(o):
    nx,ny,nz=o.Nx,o.Ny,o.Nz
    assert min(nx,ny,nz)>0 and 0<o.Volume<=1
    c=dict(grid=[nx,ny,nz],mode="solid" if nz>1 else "stress",E=o.Young,nu=o.Poisson,volume=o.Volume,radius=o.Radius,beta=o.Beta,penalty=o.Penalty,iterations=o.Iterations,spacing=[1.]*3,origin=[0.]*3)
    if not o.Domain:
        return c
    b=o.Domain.Shape.BoundBox
    c["origin"]=[b.XMin,b.YMin,b.ZMin]
    h=c["spacing"]=[b.XLength/nx,b.YLength/ny,b.ZLength/nz]
    assert min(h)>0
    def point(i,j,k):
        return A.Vector(*[x+y*z for x,y,z in zip(c["origin"],h,[i,j,k])])
    mask=c["mask"]=[]
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                p=point(i+.5,j+.5,k+.5)
                inside=lambda a:a.Shape.isInside(p,1e-7,True)
                mask.append(-1 if not inside(o.Domain) or any(map(inside,o.Exclude)) else int(any(map(inside,o.Keep))))
    if o.Support or o.Loaded:
        assert o.Support and o.Loaded,"Assign both faces"
        d=3 if nz>1 else 2
        groups=[]
        for obj,subs in (o.Support,o.Loaded):
            face=obj.Shape.getElement(subs[0])
            nodes=[]
            for k in range(nz+1 if d==3 else 1):
                for j in range(ny+1):
                    for i in range(nx+1):
                        if face.distToShape(Part.Vertex(point(i,j,k if d==3 else .5)))[0]<min(h[:d])*.51:
                            nodes.append(d*(i+(nx+1)*(j+k*(ny+1))))
            assert nodes,"No nodes on face"
            groups.append(nodes)
        fixed,loaded=groups
        c["fixed"]=[[n+a,0.] for n in fixed for a in range(d)]
        c["loads"]=[[[n+a,o.Force[a]/len(loaded)] for n in loaded for a in range(d)]]
    return c

class Job:
    def __init__(self,o):
        self.o=o
        self.c=config(o)
        o.Config=json.dumps(self.c)
        self.form=QtGui.QWidget()
        self.form.setWindowTitle("Generative Engineering")
        layout=QtGui.QVBoxLayout(self.form)
        self.status=QtGui.QLabel("Starting")
        layout.addWidget(self.status)
        self.gate=threading.Event()
        self.gate.set()
        self.stop=False
        self.q=queue.SimpleQueue()
        self.preview=o.Document.addObject("Part::Feature","DensityPreview")
        for title,fn in [("Pause",self.gate.clear),("Resume",self.gate.set),("Save JSON",self.save)]:
            btn=QtGui.QPushButton(title)
            btn.clicked.connect(fn)
            layout.addWidget(btn)
        self.timer=QtCore.QTimer(self.form)
        self.timer.timeout.connect(self.update)
        self.timer.start(250)
        threading.Thread(target=self.worker,daemon=True).start()
    def save(self):
        path=QtGui.QFileDialog.getSaveFileName(None,"Save configuration","design.json")[0]
        if path:
            with open(path,"w") as f: json.dump(self.c,f,indent=2)
    def worker(self):
        def visit(s):
            self.q.put(s)
            self.gate.wait()
            return not self.stop
        try:
            freecad_bridge.run(json.dumps(self.c),visit)
        except BaseException as e:
            self.q.put(e)
    def update(self):
        if self.q.empty():return
        while not self.q.empty():s=self.q.get()
        if isinstance(s,BaseException):
            self.status.setText(str(s))
            return
        self.o.Result=s
        r=json.loads(s)
        self.status.setText("Iteration %d   C %.4g   Δ %.4g"%(r["iteration"],r["compliance"],r["change"]))
        nx,ny,nz=self.c["grid"]
        h=self.c["spacing"]
        field=self.o.Field
        vals=r[field]
        scale=max(vals) or 1
        boxes=[]
        colors=[]
        for i,d in enumerate(r["density"]):
            if d<.45:continue
            x,y,z=i%nx,i//nx%ny,i//nx//ny
            j=x+(nx+1)*(y+(ny+1)*z) if field=="displacement" else i
            a=vals[j]/scale
            boxes.append(Part.makeBox(*h,A.Vector(*[v+t*u for v,t,u in zip(self.c["origin"],h,[x,y,z])])))
            colors.extend([(a,.4,1.-a)]*6)
        if boxes:
            self.preview.Shape=Part.makeCompound(boxes)
            self.preview.ViewObject.DiffuseColor=colors
    def reject(self):
        self.stop=True
        self.gate.set()
        self.timer.stop()
        G.Control.closeDialog()
    accept=reject

def selected():
    return next(x for x in G.Selection.getSelection() if hasattr(x,"Nx"))
def assign(k):
    o=selected()
    item=next(x for x in G.Selection.getSelectionEx() if x.SubElementNames)
    setattr(o,k,(item.Object,item.SubElementNames))
class Command:
    def __init__(self,name,fn):self.name,self.fn=name,fn
    def GetResources(self):return {"MenuText":self.name,"ToolTip":self.name}
    def Activated(self):self.fn()
def sample(solid):
    import demo
    return demo.beam(solid)

def register():
    names=[]
    for k,fn in [("Travel tolerance",tolerance),("Joint travel",travel),("Axial gap",gap),("Example planar",lambda:sample(False)),("Example solid",lambda:sample(True)),("New",create),("Support",lambda:assign("Support")),("Load",lambda:assign("Loaded")),("Optimize",lambda:G.Control.showDialog(Job(selected()))),("Surface",surface)]:
        names.append("GEPublic_"+k)
        G.addCommand(names[-1],Command(k,fn))
    return names

def surface():
    o=selected()
    c=json.loads(o.Config)
    rho=json.loads(o.Result)["density"]
    region=[-1e10]*3+[1e10]*3
    if o.Region:
        b=o.Region.Shape.BoundBox
        region=[b.XMin,b.YMin,b.ZMin,b.XMax,b.YMax,b.ZMax]
    with tempfile.TemporaryDirectory() as folder:
        path=os.path.join(folder,"surface.stl")
        freecad_bridge.surface(path,c["grid"],c["spacing"],c["origin"],rho,o.Pitch,o.StrutRadius,o.Step,region,o.Lattice)
        m=Mesh.Mesh(path)
        if not m.CountFacets:raise ValueError("Empty isosurface")
        o.Document.addObject("Mesh::Feature","Reconstruction").Mesh=m

def gap():
    """Read signed spacing of two planar face centers along the first normal."""
    faces=[f for item in G.Selection.getSelectionEx() for f in item.SubObjects
           if f.ShapeType=="Face" and isinstance(f.Surface,Part.Plane)]
    if len(faces)!=2:
        raise ValueError("Select two planar faces")
    a,b=faces
    v=a.normalAt(0,0)
    axial=(b.CenterOfMass-a.CenterOfMass).dot(v)
    A.Console.PrintMessage(f"Signed face spacing {axial:.5f} mm, normal alignment {abs(v.dot(b.normalAt(0,0))):.8f}\n")
    return axial

def travel():
    """Sample the selected moving solid against one fixed solid along world Z."""
    moving,fixed=G.Selection.getSelection()
    if "TravelZ" not in moving.PropertiesList:
        moving.addProperty("App::PropertyDistance","TravelZ","Motion")
        moving.TravelZ=10
    shape=moving.Shape.copy()
    initial=shape.Placement
    hits=[]
    for i in range(21):
        z=moving.TravelZ.Value*i/20
        shape.Placement=A.Placement(A.Vector(0,0,z),A.Rotation()).multiply(initial)
        if shape.common(fixed.Shape).Volume>1e-7:
            hits.append(z)
    A.Console.PrintMessage(f"Sampled overlap positions in mm {hits} (21 samples)\n")
    return hits

def tolerance():
    """Signed clearance samples. Negative values flag volumetric overlap."""
    moving,fixed=G.Selection.getSelection()
    if "ClearanceBudget" not in moving.PropertiesList:
        moving.addProperty("App::PropertyLength","ClearanceBudget","Motion")
        moving.ClearanceBudget=0.1
    if "TravelZ" not in moving.PropertiesList:
        moving.addProperty("App::PropertyDistance","TravelZ","Motion")
        moving.TravelZ=10
    if "MarginSamples" not in moving.PropertiesList:
        moving.addProperty("App::PropertyString","MarginSamples","Motion")
    q=moving.Shape.copy()
    start=q.Placement
    samples=[]
    for i in range(41):
        z=moving.TravelZ.Value*i/40
        q.Placement=A.Placement(A.Vector(0,0,z),A.Rotation()).multiply(start)
        overlap=q.common(fixed.Shape).Volume>1e-7
        distance=0 if overlap else q.distToShape(fixed.Shape)[0]
        samples.append([z,distance-moving.ClearanceBudget.Value,overlap])
    moving.MarginSamples=json.dumps(samples)
    A.Console.PrintMessage(f"Sampled clearance violations {sum(m<0 or hit for _,m,hit in samples)} / 41\n")
    return samples
