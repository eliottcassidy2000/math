# Turn locks for odd-wrap Rule 30 rotation repairs

**Proved.** The exact one-column and one-row genus optima persist when
arbitrarily many other rotations are changed, provided a small list of
successors is retained. All listed successors lie in the two neighboring
layers on each side. A quantitative bound also applies when some of those
turns are changed: the number of faces gained is at most the number of
changed locked turns minus the number of original seam faces they hit.
In particular, changing just one or two locked turns cannot improve
the genus, even if every unlocked turn is changed.

We use [Gauss's odd-wrap patch](gauss_rule30_odd_wrap_two_winding_seam_20261211.md),
[Riemann's exact one-column result](riemann_rule30_odd_wrap_one_column_exact_all_even_heights_20261211.md)
and [Hardy's exact one-row result](hardy_rule30_odd_time_unique_one_row_genus_20261211.md).
This extends the classes to which the exact optima apply but does not
settle unrestricted repairs or two completely free adjacent columns.

## 1. The turn bank

Mark the last layer in the odd coordinate, whose period is at least five.
The other period is even and at least four. Use the same six directions
as Gauss. A turn means a successor-table entry indexed by the *reversed
arriving* dart. Trace from every outgoing seam dart through the original
checkerboard away from the seam, stopping upon arrival back at the seam.
Let S be the union of all the directed steps of these paths. At each
external vertex, lock exactly the turns consulted by these paths.

The table gives the locked input indices; the parity column refers to the
other coordinate, namely time for a spatial seam and space for a time seam.
All other turns outside the seam are unlocked.

| Seam offset | Odd space, even | Odd space, odd | Odd time, even | Odd time, odd |
|---:|:---|:---|:---|:---|
| -2 | none | 1 | 1 | 2 |
| -1 | 1,2,3,5 | 1,3,5 | 0,1,2,4 | 0,1,2,5 |
| +1 | 1,2,3,4 | 2,3,4 | 2,3,4,5 | 1,3,4,5 |
| +2 | none | 2 | 3 | 3 |

For a direct certificate, in the transverse lift put the seam at offset
zero; the checkerboard parity at z≠0 is z−1_{z>0} modulo two. Start at
both along-seam parities in all six directions. Follow the unchanged rows
until returning to zero. All paths return within four steps, staying in
offsets [-2,2], and taking their union yields the table. The first part of
the replay implements exactly these 12 symbolic traces per axis. The table
reduces unchanged on the finite torus, since the only offset congruent to
zero in that window is zero and the along-seam period is even.

For an odd spatial width w and even height h, the bank allows
48^h · 120^((w−4)h) choices of the rotations at the ordinary vertices,
not counting the seam itself. For an odd height h and even width w the
count is 24^(2w) · 120^((h−5)w). To count, at a vertex with j locked turns
collapse their prescribed successor paths: any completion is a single
cyclic order on the resulting 6−j blocks, so there are (5−j)! choices.
The count is of admissible rotations, not of optimum embeddings.

## 2. A sparse-repair inequality

Given any proposed rotation system P, form the *clamped* system P0 by
retaining its seam rotations and restoring the checkerboard elsewhere.
Under the face permutation of P0, S is invariant and its cycles are
exactly the faces touching the seam. Its complement U has only
quadrangles: the checkerboard closes any face that avoids the seam, or
equivalently one can compare to the known patch, whose nonquadrangles
all touch the seam.

Let D be the set of darts in S whose successor actually changes from P0
to P. There are d=|D| of them, one per changed locked turn, since the
seam rotations were retained when clamping. Let ell be the number of
P0 seam faces intersecting D. The old seam faces avoiding D still occur.
Every other new face meeting S visits a dart of D: otherwise following
from any of its S darts would stay on the identical old orbit. At most d
distinct faces can be charged this way. Faces wholly in U are at least
four darts long (the graph is simple and bipartite, and its local
rotations are single 6-cycles). Thus

    F(P) ≤ F_S(P0) − ell + d + |U|/4 = F(P0) + d − ell.

It follows by Euler that

    g(P) ≥ g(P0) − floor((d−ell)/2)
         ≥ g_one-layer − floor((d−ell)/2).

The inequality proves the exact one-layer value for the entire lock-
preserving class (d=0), since the corresponding original patch is still
allowed. It also prohibits improvement whenever d−ell≤1, including any
two changed locks. To save j≥1 handles one needs at least 2j+1 changed
locks, and in fact at least 2j+ell. Changes lying only on different old
seam faces cannot help. The lock budget concerns turns, not planarity or
the number of changed vertices.

## 3. Wider strips

As an exploratory check, a local cyclic-order search on contiguous strips
of widths two, three, and four at heights 8, 10, 12, 16, 20, 24, and 32
did not beat the one-column constructions. This was a heuristic, not a
certificate. The turn inequality isolates exactly where such a repair
would have to act; it does not exclude a coordinated repair breaking
many locks in the neighboring columns.

## Exact replay

After the lifted table, 108 boards verify the two lock layouts and baseline
genus. There are 2,160 deterministic test repairs, both lock-preserving
and unconstrained, and 11,664 comparisons of local lock tables and counts.

```js
const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]], X=[[2,5,4,0,1,3],[3,4,0,5,2,1],[1,5,4,0,3,2],[3,0,5,4,2,1]];
const dx=[0,1,-1,0,-1,1],dt=[1,1,1,-1,-1,-1],mod=(a,m)=>(a%m+m)%m;
function wire(w,k,x,t,d){let j=x,v=t,a=d,word=[];do{word.push(a); j=mod(j+dx[a],w);v+=dt[a];a=(a+3)%6;if(j>=w-k)return [j,v-t,a,word.join("")];a=R[(j%2)+2*mod(v,2)][a];if(word.length>16)throw Error("loop");}while(true)}

function bank(w,h,axis){
 const seam=(x,t)=>axis==="x"?x===w-1:t===h-1, id=(x,t,d)=>6*(x+w*t)+d, m=new Map,S=new Set,L=new Map;
 for(let t=0;t<h;t++)for(let j=0;j<w;j++)if(seam(j,t))for(let d=0;d<6;d++){
  let x=j,v=t,a=d;
  do {let i=id(x,v,a);if(S.has(i))throw Error("repeat dart");S.add(i);x=mod(x+dx[a],w);v=mod(v+dt[a],h);a=(a+3)%6;
     if(seam(x,v))break;
     let g=x+w*v;if(!m.has(g))m.set(g,new Set);if(m.get(g).has(a))throw Error("dup input");m.get(g).add(a);L.set(i,[g,a]);a=R[x%2+2*(v%2)][a];
  }while(true)
 }
 return {m,S,L};
}
const T=[[3,2,0,4,5,1],[3,0,1,5,2,4]];
// Transverse offset z is lifted. Only parity of the other coordinate matters.
for(const axis of ["x","t"]){
 const got=new Map;
 for(let p=0;p<2;p++)for(let d=0;d<6;d++){
  let z=0,u=p,a=d,n=0;
  do{
   z+=axis==="x"?dx[a]:dt[a];u+=axis==="x"?dt[a]:dx[a];a=(a+3)%6;n++;
   if(Math.abs(z)>2||n>4)throw Error("lifted segment range");
   if(!z)break;
   const pz=mod(z-(z>0?1:0),2),pu=mod(u,2),j=[z,pu].join();
   if(!got.has(j))got.set(j,new Set);
   got.get(j).add(a);
   a=R[axis==="x"?pz+2*pu:pu+2*pz][a];
  }while(true);
 }
 for(const z of [-2,-1,1,2])for(let p=0;p<2;p++)
  if([...(got.get([z,p].join())??[])].sort().join()!==expect(axis,z,p).join())
   throw Error("lifted turn locks");
}
function faces(w,h,P){
 const F=[], vis=new Set;
 for(let i=0;i<6*w*h;i++){
  if(vis.has(i))continue;
  const path=[];let j=i;
  do{
   if(vis.has(j))throw Error("face repeat");vis.add(j);path.push(j);
   let a=j%6,v=(j-a)/6,x=mod(v%w+dx[a],w),t=mod(Math.floor(v/w)+dt[a],h);
   const k=x+w*t;j=6*k+P[k][(a+3)%6];
  }while(j!==i);
  F.push(path);
 }
 return F;
}
function expect(axis,rel,p){
 const tables={
  x:[ [[],[1]], [[1,2,3,5],[1,3,5]], [[1,2,3,4],[2,3,4]], [[],[2]] ],
  t:[ [[1],[2]], [[0,1,2,4],[0,1,2,5]], [[2,3,4,5],[1,3,4,5]], [[3],[3]] ]
 };
 return tables[axis][[-2,-1,1,2].indexOf(rel)]?.[p]??[];
}
const rotations=[];
function visit(list,rest){
 if(!rest.length){const p=[];for(let i=0;i<6;i++)p[list[i]]=list[(i+1)%6];rotations.push(p);return}
 for(let i=0;i<rest.length;i++)visit([...list,rest[i]],rest.filter((_,j)=>j!==i));
}
visit([0],[1,2,3,4,5]);
const need=(p,msg)=>{if(!p)throw Error(msg)};
let s=53873,test=0,boards=0,lock_checks=0;
function rnd(n){s^=s<<13;s^=s>>>17;s^=s<<5;return(s>>>0)%n}
for(const axis of ["x","t"])for(let odd=5;odd<=15;odd+=2)for(let even=4;even<=20;even+=2){
 const w=axis==="x"?odd:even,h=axis==="x"?even:odd, A=w*h;
 const isSeam=(x,t)=>axis==="x"?x===w-1:t===h-1;
 const {m,S,L}=bank(w,h,axis);need(S.size===(axis==="x"?14:16)*even,"bank size");
 const ref=Array.from({length:A},(_,k)=>R[k%w%2+2*(Math.floor(k/w)%2)]);
 const allowed=ref.map((p,k)=>{
  const x=k%w,t=Math.floor(k/w);
  if(isSeam(x,t))return rotations;
  let rel=axis==="x"?x-(w-1):t-(h-1);
  if(rel<-(odd-1)/2)rel+=odd;
  const mask=[...(m.get(k)??[])].sort();
  need(mask.join()===expect(axis,rel,(axis==="x"?t:x)%2).join(),"lock table");
  const ok=rotations.filter(r=>mask.every(j=>r[j]===p[j]));
  need(ok.length===[120,24,6,2,1,1][mask.length],"lock extensions");
  lock_checks++;return ok;
 });
 const base=ref.map((p,k)=>{
  const x=k%w,t=Math.floor(k/w);
  return !isSeam(x,t)?p:axis==="x"?X[t%4]:T[x%2];
 });
 const b=faces(w,h,base);
 const genus=axis==="x"?(w+1)*h/4+(h%4?1:0):w*(h+1)/4;
 need(1+A-b.length/2===genus,"known optimum");
 for(let tr=0;tr<20;tr++){
  const P=base.map((p,k)=>rnd(4)===0?(tr%2?allowed[k][rnd(allowed[k].length)]:rotations[rnd(120)]):p);
  const clamp=ref.map((p,k)=>isSeam(k%w,Math.floor(k/w))?P[k]:p);
  const f0=faces(w,h,clamp), f=faces(w,h,P), touched=new Set;
  for(const [i,[k,d]] of L)if(P[k][d]!==ref[k][d])touched.add(i);
  const hit=f0.filter(path=>path.some(i=>touched.has(i))).length;
  const bound=f0.length+touched.size-hit;
  need(f.length<=bound,"turn budget");
  need(f0.length<=b.length,"clamped optimum");
  if(tr%2)need(!touched.size,"lock retention");
  test++;
 }
 boards++;
}
console.log({boards,test,lock_checks});

```
