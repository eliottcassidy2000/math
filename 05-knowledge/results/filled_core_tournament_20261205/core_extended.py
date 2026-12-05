"""Exact swept-square triangulation of the unfilled F bundle over pants."""
from fractions import Fraction as Q
from collections import Counter
from itertools import product as cart,combinations
import json,pathlib,sys
from caps import product
from marked_bars_45_67 import audit,bd
W,H=11,7
initial=((2,3),(5,3),(8,3))
outer=((0,0),(W,0),(W,H),(0,H))
def kt(xs):return tuple(sorted(xs))
def quad(a,b,c,d):return [(a,b),(c,b),(c,d),(a,d)]
def fan(corners):
 p=list(dict.fromkeys(corners))
 if len(p)<3:return []
 i=p.index(min(p));p=p[i:]+p[:i]
 return [kt((p[0],p[j],p[j+1])) for j in range(1,len(p)-1)]
def base_fiber():
 return sorted({t for i,j in cart(range(W),range(H)) if (i,j) not in initial for t in fan(quad(i,j,i+1,j+1))})
def swap(state,L,R):
 s=list(state); left=s[L];right=s[R];s0=list(s)
 assert right[0]>left[0] and left[1]==right[1]
 history=[]
 def walk(j,axis,delta,count):
  for _ in range(count):
   q=list(s[j]);q[axis]+=delta;s[j]=tuple(q);history.append(tuple(s))
 walk(L,1,-1,2);walk(R,0,-1,right[0]-left[0]);walk(L,0,1,right[0]-left[0]);walk(L,1,1,2)
 assert s[L]==s0[R] and s[R]==s0[L]
 return history
def winding_half(states,L,R):
 # Every change of quadrant stays counterclockwise (zeros allow radial motion).
 d=[(s[L][0]-s[R][0],s[L][1]-s[R][1]) for s in states]
 assert d[0][0]<0 and d[0][1]==0 and d[-1]==(-d[0][0],0)
 assert all(y<=0 for x,y in d)
 assert all(a*d-b*c>=0 for (a,b),(c,d) in zip(d,d[1:]))
 assert any(y<0 for x,y in d)
def between(S,T,t):
 mov=[i for i in range(3) if S[i]!=T[i]];assert len(mov)==1
 r=mov[0];a,b=S[r];c,d=T[r]
 assert abs(a-c)+abs(b-d)==1
 X={(i,i) for i in range(W+1)}|{(a,c),(a+1,c+1)}
 Y={(i,i) for i in range(H+1)}|{(b,d),(b+1,d+1)}
 X=sorted(X,key=sum);Y=sorted(Y,key=sum)
 assert not any(sum(a)==sum(b) for L in (X,Y) for a,b in zip(L,L[1:]))
 rooms=Counter()
 for k,(s,u) in enumerate(zip(X,X[1:])):
  for l,(v,w) in enumerate(zip(Y,Y[1:])):
   x=Q(sum(s)+sum(u),4);y=Q(sum(v)+sum(w),4)
   if any(Q(a+c,2)<x<Q(a+c,2)+1 and Q(b+d,2)<y<Q(b+d,2)+1 for (a,b),(c,d) in zip(S,T)):continue
   bot=[(*a,t) for a in quad(s[0],v[0],u[0],w[0])]
   top=[(*a,t+1) for a in quad(s[1],v[1],u[1],w[1])]
   cen=tuple(sum(Q(i) for i in z)/8 for z in zip(*(bot+top)))
   faces=fan(bot)+fan(top)
   for i in range(4):
    j=(i+1)%4;faces+=fan([bot[i],bot[j],top[j],top[i]])
   for f in faces:
    F=kt((cen,*f));assert len(set(F))==4;rooms[F]+=1
 assert set(rooms.values())=={1}
 return sorted(rooms)
def monodromy(name,states,ft):
 G=[];L=len(states)-1
 for t,(S,T) in enumerate(zip(states,states[1:])):G.extend(between(S,T,t))
 assert len(set(G))==len(G)
 BA=bd(G);first={kt((*x,0) for x in t) for t in ft};last={kt((*x,L) for x in t) for t in ft}
 assert {f for f in BA if len({w[2] for w in f})==1}==first|last
 report=audit(G,3)
 assert report['boundary_components']==1 and report['boundary_facets']==len(BA)
 return G,L,report
def lift(i,j,k):return (i,j,k)
def main(out):
 out.mkdir(exist_ok=True)
 statesB=[initial]+swap(initial,0,1)
 winding_half(statesB,0,1)
 C1=[initial]+swap(initial,1,2);C2=[C1[-1]]+swap(C1[-1],2,1)
 winding_half(C1,1,2);winding_half(C2,2,1)
 statesC=C1+C2[1:]
 ft=base_fiber()
 ring=list(range(12));ring[3],ring[4]=ring[4],ring[3];ring[9],ring[10]=ring[10],ring[9]
 disk=sorted(kt((ring[i],ring[(i+1)%12],12)) for i in range(12))
 fs={x:i for i,x in enumerate(sorted({x for f in ft for x in f}))}
 core=product(sorted(kt(fs[x] for x in t) for t in ft),disk,lambda x,y:(0,x,y))
 rows={}
 for b,name,st,hpos in [(1,'B',statesB,(0,3)),(2,'C',statesC,(6,9))]:
  G,L,r=monodromy(name,st,ft)
  # All time-level orders restrict to the same xy order at both ends.
  vi=sorted({v for f in G for v in f});ix={v:i for i,v in enumerate(vi)}
  band=product(sorted(kt(ix[v] for v in f) for f in G),[(0,1)],lambda x,y:(b,x,y))
  def relabel(a):
   u,x,y=a;i,j,t=vi[x]
   if t==0 or t==L:
    k=hpos[t==L]; edge=sorted((ring[k],ring[(k+1)%12]))
    return (0,fs[i,j],edge[y])
   return a
  # Intersect exactly at the two prescribed entire fiber×interval collars.
  s=set(bd(core));z={kt(relabel(v) for v in f) for f in bd(band)}
  expected=sum(3*len(ft) for j in range(2))
  assert len(s&z)==expected
  added=[kt(relabel(v) for v in f) for f in band]
  assert len(set(added))==len(added)
  core+=added
  rows[name]={'swept_3D':r,'band4_facets':len(band),'width':L,'states':st,'base_attachment_edges_ring_positions':list(hpos)}
  if name=='C':
   # One exposed end of the transverse interval closes via a free boundary
   # arc on the central disk, from end edge back to start edge.
   # With this ring order both appropriate endpoint labels are transverse 0.
   qid=1; qq=initial[qid]; h0,h1=hpos
   si=sorted((ring[h0],ring[h0+1]));sj=sorted((ring[h1],ring[h1+1]))
   assert sj[0]==ring[h1+1] and si[0]==ring[h0]
   closing=[ring[i%12] for i in range(h1+1,h0+13)]
   # That long side would cross B. The short arc between attachment edges
   # belongs to transverse level 1 instead, from ring[h1] back to ring[h0+1].
   assert sj[1]==ring[h1] and si[1]==ring[h0+1]
   closing=list(reversed([ring[i] for i in range(h0+1,h1+1)]))
   # The q boundary squares trace a closed time-marked torus on this
   # boundary circle; each square side sweeps as a strip.
   corner=[]
   for t,state in enumerate(st):
    a,c=state[qid]
    corner.append([relabel((b,ix[p],1)) if p in ix else None for p in [(a,c,t),(a+1,c,t),(a+1,c+1,t),(a,c+1,t)]])
   assert all(all(p is not None for p in row) for row in corner)
   close_vertices=[[(0,fs[p],z) for p in quad(qq[0],qq[1],qq[0]+1,qq[1]+1)] for z in closing[1:-1]]
   corner+=close_vertices
   # Track marked corners even when edge triangulation subdivides a
   # diagonal track midway; save the planar addresses as source data.
   rows[name]['corner_marked_square_samples']=corner
   rows[name]['corner_transverse_level']=1
   def winding(v):
    assert v[0]==v[-1];n=0
    for (a,b),(c,d) in zip(v,v[1:]):
     det=a*d-b*c
     if b<=0<d and det>0:n+=1
     if d<=0<b and det<0:n-=1
     assert not (det==0 and a*c+b*d<=0), 'winding line hits puncture'
    return n
   wind={}
   for j,label in enumerate(('p','q','y')):
    d=[(s[qid][0]-s[j][0]-Q(1,2),s[qid][1]-s[j][1]-Q(1,2)) for s in st]
    wind[label]=winding(d)
   assert wind=={'p':0,'q':0,'y':1}
   rows[name]['co_moving_q_time_winding'] = wind
   rows[name]['base_closing_arc_vertices']=closing
   rows[name]['base_closing_arc_vertices']=closing
   def at_q(t):
    i=int(t)
    if i==L:return st[i][qid]
    return tuple(a+(b-a)*(t-i) for a,b in zip(st[i][qid],st[i+1][qid]))
   def edge_u(v,k):
    x,y,t=v;a,c=at_q(t);s=x-a;w=y-c
    if not (0<=s<=1 and 0<=w<=1):return None
    if k==0 and w==0:return s
    if k==1 and s==1:return 1+w
    if k==2 and w==1:return 3-s
    if k==3 and s==0:return 4-w
   chart=[]
   for f in bd(G):
    for k in range(4):
     u=[edge_u(v,k) for v in f]
     if None in u:continue
     ids=[relabel((b,ix[v],1)) for v in f]
     chart.append((ids,[(x,v[2]) for x,v in zip(u,f)]))
   # Finish the torus along free edges of the central base disk.
   qxy=quad(qq[0],qq[1],qq[0]+1,qq[1]+1)
   for j,(za,zb) in enumerate(zip(closing,closing[1:])):
    for k in range(4):
     A=fs[qxy[k]];B=fs[qxy[(k+1)%4]]
     xy={ (0,x,z):(k+int(x==B),L+j+int(z==zb)) for x in (A,B) for z in (za,zb) }
     for f in product([kt((A,B))],[kt((za,zb))],lambda x,z:(0,x,z)):
      chart.append((f,[xy[v] for v in f]))
   tf=[kt(t) for t,uv in chart]
   assert len(set(tf))==len(tf)
   E=Counter(e for t in tf for e in combinations(t,2))
   assert set(E.values())=={2} and len({v for f in tf for v in f})-len(E)+len(tf)==0
   phase={};period=L+len(closing)-1
   area=Q(0)
   for t,uv in chart:
    (a,c),(d,e),(f,g)=uv;det=(d-a)*(g-c)-(e-c)*(f-a)
    assert det;area+=abs(det)/Q(2)
    for id,(u,v) in zip(t,uv):
     u%=4;v%=period
     if id in phase:assert phase[id]==(u,v)
     phase[id]=(u,v)
   assert len(set(phase.values()))==len(phase) and area==4*period
   def mark(axis):
    a=sorted((uv[axis],v) for v,uv in phase.items() if uv[1-axis]==0)
    z=[v for c,v in a]
    assert all(kt((x,y)) in E for x,y in zip(z,z[1:]+z[:1]))
    return z
   horizontal=[kt(relabel((b,ix[v],1)) for v in f) for f in G]
   horizontal+=product(sorted(kt(fs[x] for x in f) for f in ft),sorted(kt((za,zb)) for za,zb in zip(closing,closing[1:])),lambda a,z:(0,a,z))
   horizontal=sorted(horizontal);assert len(horizontal)==len(set(horizontal))
   assert set(tf)<=bd(horizontal)
   rows[name]['horizontal_C']=horizontal
   rows[name]['corner_torus']={'facets':tf,'target_periods':[4,period],
    'chart_lifts':chart, 'meridian_edge_walk':mark(0),'co_moving_time_edge_walk':mark(1),
    'paper_corner_slope_in_orders_meridian_then_time':[3,1]}
 final=sorted(core);assert len(final)==len(set(final))
 result=audit(final,4)
 B=bd(final);BF={g for f in B for g in combinations(f,3)}
 assert set(rows['C']['corner_torus']['facets'])<=BF
 assert set(rows['C']['horizontal_C'])<=B
 result['marked_corner_triangles']=len(rows['C']['corner_torus']['facets'])
 (out/'unfilled_core.json').write_text(json.dumps({'facets':final,'boundary_facets':sorted(bd(final)),
 'fiber_vertices':[a for a,i in sorted(fs.items(),key=lambda y:y[1])],'base_ring':ring,'attachments':rows,'report':result},separators=(',',':'))+'\n')
 print(json.dumps({'core':result,'bands':{k:{kk:vv for kk,vv in v.items() if kk not in ['states','corner_marked_square_samples','corner_torus','horizontal_C']} for k,v in rows.items()}},indent=2))
if __name__=='__main__':main(pathlib.Path(sys.argv[1] if len(sys.argv)>1 else 'core_out'))
