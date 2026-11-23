SetFactory("OpenCASCADE");
// simple3: series 2-port TSV, clean topology. Units: um, L0=1e-6
//
// Signal node (ONE conductor, attribute 6):
//   traceA (x in [-5,60], +X end -> Port 1) + Cu via (10x10, z in [0,50])
//   + neck (10x10, z in [-2,0]) + bottom pad (12x12, z in [-4,-2] -> Port 2).
//   All four touch face-to-face -> one node. True series path trace->via->neck->pad.
//
// Ground node (attribute 5, PEC): bottom plate 120x120, z in [-2,0], with a
//   20x20 central opening. The 10x10 neck passes through the opening with a
//   5um air gap to the plate -> NO short to ground.
//
// Ports (both on the domain boundary, planar outer metal faces):
//   Port 1 = traceA +X end face  (x=+60, y in [-3,3], z in [50,52])
//   Port 2 = pad bottom face     (z=-4,  x,y in [-6,6])
tsv=10.0; tox=0.5; h=50.0; box=60.0; gndT=2.0; traceT=2.0;
traceW=6.0; padW=12.0; holeW=20.0; neckW=10.0;
airBotZ=-gndT-traceT;   // = -4 : domain bottom = pad bottom face
airTopZ=h+47.0;         // = 97 : domain top (same as simple2)

Box(1) = {-box,-box,airBotZ, 2*box,2*box, airTopZ-airBotZ};   // air (domain)
Box(2) = {-box,-box,0, 2*box,2*box,h};                          // Si
Box(3) = {-tsv/2-tox,-tsv/2-tox,0, tsv+2*tox,tsv+2*tox,h};     // oxide
Box(4) = {-tsv/2,-tsv/2,0, tsv,tsv,h};                          // Cu via
Box(5) = {-box,-box,-gndT, 2*box,2*box,gndT};                   // ground plate
Box(6) = {-holeW/2,-holeW/2,-gndT, holeW,holeW,gndT};           // opening (air) in plate
Box(7) = {-neckW/2,-neckW/2,-gndT, neckW,neckW,gndT};           // neck (signal)
Box(8) = {-padW/2,-padW/2,-gndT-traceT, padW,padW,traceT};      // bottom pad (signal)
Box(9) = {-tsv/2,-traceW/2,h, box,traceW,traceT};               // traceA (+X to wall)

v() = BooleanFragments{ Volume{1}; Delete; }{ Volume{2,3,4,5,6,7,8,9}; Delete; };

si()={}; ox()={}; metal()={}; gnd()={};
tol=0.3;
For i In {0:#v()-1}
  bb()=BoundingBox Volume{v(i)};
  xmin=bb(0); ymin=bb(1); zmin=bb(2); xmax=bb(3); ymax=bb(4); zmax=bb(5);
  dx=xmax-xmin; dy=ymax-ymin; dz=zmax-zmin;
  inSi =(zmin>=-tol)*(zmax<=h+tol)*(dz>10);
  inPlt=(zmin>=-gndT-tol)*(zmax<=tol)*(dz>0.5)*(dz<=gndT+1);
  inPad=(zmin>=-gndT-traceT-tol)*(zmax<=-gndT+tol)*(dz>0.5);
  inTr =(zmin>=h-tol)*(zmax<=h+traceT+tol)*(dz>0.5)*(dz<=traceT+1);
  // Si layer
  If(inSi && dx<=tsv+0.3 && dy<=tsv+0.3) metal()+={v(i)};                       // via 10x10
  If(inSi && dx>tsv+0.3 && dx<=tsv+2*tox+0.3 && dy>tsv+0.3 && dy<=tsv+2*tox+0.3) ox()+={v(i)}; // oxide 11x11
  If(inSi && (dx>tsv+2*tox+0.3 || dy>tsv+2*tox+0.3)) si()+={v(i)};             // Si frame
  // plate layer z in [-2,0]
  If(inPlt && dx>8 && dx<=neckW+0.3 && dy>8 && dy<=neckW+0.3) metal()+={v(i)}; // neck 10x10
  If(inPlt && (dx>30 || dy>30)) gnd()+={v(i)};                                  // plate frame
  // pad layer z in [-4,-2]
  If(inPad && dx>=padW-0.3 && dx<=padW+0.3 && dy>=padW-0.3 && dy<=padW+0.3) metal()+={v(i)}; // pad
  // trace layer z in [50,52]
  If(inTr && dy<=traceW+0.3) metal()+={v(i)};                                   // traceA (dy~6)
EndFor
used()={}; used()+=si(); used()+=ox(); used()+=metal(); used()+=gnd();
air()={};
For i In {0:#v()-1}
  isUsed=0; For j In {0:#used()-1} If(v(i)==used(j)) isUsed=1; EndIf EndFor
  If(!isUsed) air()+={v(i)}; EndIf
EndFor

If(#air()>0)   Physical Volume(1)={air()}; EndIf
If(#si()>0)    Physical Volume(2)={si()}; EndIf
If(#ox()>0)    Physical Volume(3)={ox()}; EndIf
If(#gnd()>0)   Physical Volume(5)={gnd()}; EndIf
If(#metal()>0) Physical Volume(6)={metal()}; EndIf

allv()={}; allv()+=air(); allv()+=si(); allv()+=ox(); allv()+=gnd(); allv()+=metal();
bnd()={}; For i In {0:#allv()-1} bnd()+=Boundary{Volume{allv(i)};}; EndFor
pec()={}; p1()={}; p2()={}; absb()={}; eps=0.4;
For i In {0:#bnd()-1}
  s=Abs(bnd(i)); bb()=BoundingBox Surface{s};
  xmin=bb(0); ymin=bb(1); zmin=bb(2); xmax=bb(3); ymax=bb(4); zmax=bb(5);
  cx=(xmin+xmax)/2; cy=(ymin+ymax)/2;
  dx=xmax-xmin; dy=ymax-ymin; dz=zmax-zmin;
  // a face is on the domain boundary only if its own plane is a domain plane
  isXf=(dx<0.5); isYf=(dy<0.5); isZf=(dz<0.5);
  onOuter=0;
  If(isXf) onOuter=(xmin<-box+eps)+(xmax>box-eps); EndIf
  If(isYf) onOuter=(ymin<-box+eps)+(ymax>box-eps); EndIf
  If(isZf) onOuter=(zmin<airBotZ+eps)+(zmax>airTopZ-eps); EndIf
  onOuter=(onOuter>0);
  // Port 1: trace +X end face
  isP1=(dx<0.5)*(xmax>box-eps)*(zmin>=h-eps)*(zmax<=h+traceT+eps)*(Abs(cy)<=traceW/2+eps);
  // Port 2: pad bottom face
  isP2=(dz<0.5)*(zmin<=airBotZ+eps)*(dx>10)*(dx<14)*(dy>10)*(dy<14);
  If(isP1) p1()+={s}; EndIf
  If(isP2) p2()+={s}; EndIf
  If(onOuter*(!isP1)*(!isP2)) absb()+={s}; EndIf
EndFor
// PEC: non-outer faces of the ground plate
For i In {0:#gnd()-1}
  gb()=Boundary{Volume{gnd(i)};};
  For j In {0:#gb()-1}
    gs=Abs(gb(j)); bb()=BoundingBox Surface{gs};
    xmin=bb(0); ymin=bb(1); zmin=bb(2); xmax=bb(3); ymax=bb(4); zmax=bb(5);
    dx=xmax-xmin; dy=ymax-ymin; dz=zmax-zmin;
    onOuter=0;
    If(dx<0.5) onOuter=(xmin<-box+eps)+(xmax>box-eps); EndIf
    If(dy<0.5) onOuter=(ymin<-box+eps)+(ymax>box-eps); EndIf
    If(dz<0.5) onOuter=(zmin<airBotZ+eps)+(zmax>airTopZ-eps); EndIf
    onOuter=(onOuter>0);
    If(!onOuter) pec()+={gs}; EndIf
  EndFor
EndFor
If(#absb()>0) Physical Surface(10)={absb()}; EndIf
If(#pec()>0)  Physical Surface(11)={pec()}; EndIf
If(#p1()>0)   Physical Surface(12)={p1()}; EndIf
If(#p2()>0)   Physical Surface(13)={p2()}; EndIf

// Mesh
Mesh.CharacteristicLengthMin=1.5; Mesh.CharacteristicLengthMax=8.0; Mesh.Algorithm3D=10;
Field[1]=Box; Field[1].VIn=0.8; Field[1].VOut=8; Field[1].XMin=box-8; Field[1].XMax=box+1; Field[1].YMin=-traceW-2; Field[1].YMax=traceW+2; Field[1].ZMin=h-2; Field[1].ZMax=h+traceT+2;
Field[2]=Box; Field[2].VIn=0.8; Field[2].VOut=8; Field[2].XMin=-padW-2; Field[2].XMax=padW+2; Field[2].YMin=-padW-2; Field[2].YMax=padW+2; Field[2].ZMin=airBotZ-1; Field[2].ZMax=gndT+2;
Field[3]=Box; Field[3].VIn=0.8; Field[3].VOut=8; Field[3].XMin=-box; Field[3].XMax=box; Field[3].YMin=-box; Field[3].YMax=box; Field[3].ZMin=-gndT-1; Field[3].ZMax=h+1;
Field[4]=Min; Field[4].FieldsList={1,2,3};
Background Field=4;
