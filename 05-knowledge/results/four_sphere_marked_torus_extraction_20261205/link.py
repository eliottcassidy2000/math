import json, pathlib, sys
import snappy
from spherogram import Crossing,Strand,Link
def plat(n=0,circle=True):
    crossings=[]; current=[]; start=[Strand('top'+str(i)) for i in range(4)]
    current=[s[1] for s in start]
    def connect(x,y):x[0][x[1]]=y
    def braid(j,sgn):
        X=Crossing('twist'+str(len(crossings)));crossings.append(X)
        t0,t1,b0,b1=(0,3,1,2) if sgn==1 else (1,0,2,3)
        X[t0]=current[j];X[t1]=current[j+1]
        current[j],current[j+1]=X[b0],X[b1]
    for _ in range(4):braid(1,1)
    if circle:
        rows=[]
        for row in [0,1]:
            left=[]
            for j in [0,1]:
                X=Crossing('J'+str(row)+str(j));crossings.append(X)
                N,W,S,E=(1,2,3,0) if row==0 else (0,1,2,3)
                X[N]=current[j];current[j]=X[S];left.append((X[W],X[E]))
            connect(left[0][1],left[1][0]);rows.append(left)
        connect(rows[0][0][0],rows[1][0][0]);connect(rows[0][1][1],rows[1][1][1])
    for _ in range(abs(n)*2):braid(0,1 if n>0 else -1)
    for a,b in [(0,1),(2,3)]:connect(start[a][0],start[b][0])
    for a,b in [(0,3),(1,2)]:connect(current[a],current[b])
    L=Link(crossings+start)
    return L
def export(M,out,stuff):
    return {"isometry_or_triangulation_signature":M.triangulation_isosig(decorated=True),
        "tetrahedron_face_pairings":M._get_tetrahedra_gluing_data(),
        "tetrahedron_peripheral_curves":M._get_cusp_indices_and_peripheral_curve_data(),
        "tetrahedra":M.num_tetrahedra(),"homology":str(M.homology()),**stuff}
def go(out):
    out.mkdir(exist_ok=True,parents=True)
    L=plat()
    assert len(L.link_components)==2 and L.linking_number()==0
    labels=[[i.crossing.label for i in comp] for comp in L.link_components]
    j=next(i for i,c in enumerate(labels) if not any(x.startswith('twist') for x in c))
    M=L.exterior()
    # The meridional filling of each component leaves an unknot exterior.
    for cusp in range(2):
        X=M.copy();X.dehn_fill((1,0),cusp);X=X.filled_triangulation()
        assert str(X.homology())=='Z'
        assert X.fundamental_group().num_generators()==1
    signs={}
    for twist in [1,2,3]:
        N=plat(twist,False).exterior()
        for sign in [-1,1]:
            Y=M.copy();Y.dehn_fill((1,sign*twist),j);Y=Y.filled_triangulation()
            if Y.is_isometric_to(N):signs[twist]=sign
    assert len(signs)==3 and len(set(signs.values()))==1,signs
    (out/'figure4_link.json').write_text(json.dumps(export(M,out,{"paper_piece":"Figure 4 link exterior; oriented model","pd":L.PD_code(),"J_cusp":j,"component_crossings":labels,"filling_matches_numbered_plat_test":signs}),indent=2,default=list)+'\n')
    for p in [5,7,11]:
        B=Link(braid_closure=[1]*p)
        E=B.exterior()
        assert str(E.homology())=='Z'
        (out/f'companion_{p}.json').write_text(json.dumps(export(E,out,{"paper_piece":f"E(T(2,{p})); local template, not a detector-approved prime choice","pd":B.PD_code()}),indent=2,default=list)+'\n')
    print("crossing circle index",j,"PD",L.PD_code(),"fill-regression",signs,"tetrahedra",M.num_tetrahedra(),"identify",M.identify())
if __name__=='__main__':go(pathlib.Path(sys.argv[1]))
