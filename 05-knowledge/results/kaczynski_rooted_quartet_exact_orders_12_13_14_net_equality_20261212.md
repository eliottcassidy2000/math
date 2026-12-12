# The exact rooted-quartet minima at 12, 13 and 14 nonroot labels

Extend [Euler's exact orders through eleven](https://app.slack.com/archives/C0CR5PHT4LR/p1797077255208399) to **54, 63, 74** at 12, 13 and 14 labels. These are unrestricted zero-noise minima among rooted signed quartets in the transitive determinant fiber. No affine-line template is assumed.

## Literal witnesses

Keep comparisons as vertices of the selected line-graph reader. Within each listed connected comparison component read a spanning tree. In the table a pentagon is given as a cyclic sequence of original labels. The **net** on 0,1,2,3,4,5 is the triangle on 0,1,2 with the pendant edges 03,14,25.

| Labels | Comparison components | Reads |
|---:|---:|---:|
|12|11 pentagons, one 11-edge tree|54|
|13|14 pentagons, one 8-edge graph|63|
|14|15 pentagons, one net, one 10-edge graph|74|

The full component lists are in the replay; none are produced by a search in the replay. It checks every proper union up to complement (2,047; 16,383; 65,535). First it looks for a whole component that remains induced; the selected pentagons and the net are non-permutation graphs. For the small remaining family, it checks the induced-two-edge-path orientation equations on the union and its complement. In any transitive orientation both edges through the center of such a path must point both in or both out. A sign contradiction is a sufficient certificate of non-permutation; no completeness of the sign test is assumed. Every tested union fails at least one test. Gauss's [permutation-fiber criterion](tournament_rooted_quartet_permutation_fiber_20261212.md) then gives reconstruction up to reversal. The component-size bound gives the matching lower bound at 13; the [odd-degree bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797077167711569) gives it at 12 and 14.

## When the degree bound has zero slack

There is a rigid equality case before ceiling: suppose m is even and a successful comparison partition meets the exact component upper bound (N−m/6)/5, where N=binom(m,2). Then the components are **pentagons and a vertex-disjoint spanning collection of nets**. This is necessary, not sufficient; all proper unions still need exclusion.

To prove it, Euler's odd-incidence charge is tight for every component and every label. Five-edge components must be pentagons. An e-edge component with e>=7 cannot attain 6(e−5) odd incidences, since it is connected on at most e+1 labels. A six-edge component must attain six odd incidences. On six labels it is unicyclic, with exactly three nonleaf vertices: at most three because all degrees are odd and the total degree is twelve, and at least three to contain a cycle. Thus the core is a triangle and its three remaining vertices are leaves, one at each corner. On seven labels it is a tree with six odd-degree vertices and one even-degree vertex. It has at most two branching vertices (each uses at least two extra degrees over a leaf), plus at most one degree-two vertex. Its nonleaves form a path on at most three vertices. Such a tree is a permutation graph: the three-vertex spine with a leaf at each position, with spine 0−1−2 and leaves 3,4,5, has orders (0,3,4,2,1,5) and (3,1,0,4,5,2). Delete unused leaves/spine positions and replace leaf slots by blocks in the same relative order to get all the cases here. Thus a six-edge component with six odd incidences must be the net.

Tightness forces each label to belong to exactly one net, so 6 divides m, and the remaining N−m edges must be divisible by 5. Equivalently the only possible orders for this unrounded equality are m=0 or 18 mod 30. This identifies the exact design problem on that subsequence without asserting its existence.

## Exact replay

```js
const D=[{"n":12,"k":12,"trials":210,"reach":199,"P":[[1,5,7,11,6],[0,6,5,2,10],[4,6,10,8,9],[1,3,10,4,8],[0,2,9,5,4],[1,4,7,6,9],[3,5,8,11,9],[0,9,7,10,11],[1,7,2,3,11],[0,1,2,6,8],[2,4,3,7,8]],"R":[[0,3],[0,5],[0,7],[1,10],[2,11],[3,6],[3,8],[4,11],[5,10],[5,11],[9,10]]},{"n":13,"k":15,"trials":166,"reach":73,"P":[[3,7,12,5,8],[1,3,5,4,6],[3,6,8,12,9],[1,5,2,11,12],[0,5,7,11,10],[0,6,2,3,11],[3,4,7,8,10],[4,8,9,5,10],[1,9,6,5,11],[2,7,6,10,9],[1,7,9,11,8],[0,2,10,12,4],[0,1,2,4,9],[0,3,12,2,8]],"R":[[0,7],[0,12],[1,4],[1,10],[4,11],[6,11],[6,12],[7,10]]},{"n":14,"k":17,"trials":225,"reach":138,"P":[["net",[0,1,2,3,4,5]],["cycle",[2,7,5,3,13]],["cycle",[2,6,5,12,11]],["cycle",[1,5,9,10,8]],["cycle",[2,3,4,8,12]],["cycle",[0,4,13,1,6]],["cycle",[1,7,8,9,11]],["cycle",[3,6,8,11,10]],["cycle",[0,5,10,4,9]],["cycle",[4,6,13,7,12]],["cycle",[3,8,5,13,9]],["cycle",[0,7,9,12,13]],["cycle",[0,11,13,10,12]],["cycle",[2,4,11,7,10]],["cycle",[3,7,4,5,11]],["cycle",[1,3,12,6,10]]],"R":[[0,8],[0,10],[1,9],[1,12],[2,8],[2,9],[6,7],[6,9],[6,11],[8,13]]}];

function certify(I0){
 const n=I0.n,E=[],I=Array.from({length:n},()=>Array(n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){I[i][j]=I[j][i]=E.length;E.push([i,j]);}
 const N=E.length,B=E.map((_,i)=>1n<<BigInt(i)),F=(1n<<BigInt(N))-1n;
 const bits=V=>V.reduce((s,[i,j])=>s|B[I[i][j]],0n);
 const clique=v=>v.flatMap((x,i)=>v.slice(i+1).map(y=>[x,y]));
 let C=I0.P.map(item=>{
  const isNet=item[0]==="net",v=typeof item[0]==="string"?item[1]:item;
  const L=isNet?[[v[0],v[1]],[v[1],v[2]],[v[2],v[0]],...v.slice(0,3).map((x,i)=>[x,v[i+3]])]:v.map((x,i)=>[x,v[(i+1)%v.length]]);
  return {m:bits(L),a:bits(clique(v))};
 });
 const R=bits(I0.R),M=C.reduce((s,v)=>s|v.m,R);
 let sizes=I0.P.map(v=>v[0]==="net"?6:5).reduce((s,x)=>s+x,I0.R.length);
 if(M!==F||sizes!==N)throw Error("partition");
 let conn=1<<I0.R[0][0],last=-1;
 while(conn!==last){last=conn;for(let [u,v] of I0.R){let q=1<<u|1<<v;if(conn&q)conn|=q;}}
 if(I0.R.some(([u,v])=>!(conn&(1<<u|1<<v))))throw Error("disconnected component");
 function bad(f){
  const z=Array.from({length:N},(_,i)=>i),v=new Int8Array(N),find=x=>{let t=x,p=0;while(z[t]!==t){p^=v[t];t=z[t];}return [t,p];};
  const on=(a,b)=>!!(f&B[I[a][b]]);
  for(let a=0;a<n;a++)for(let b=0;b<n;b++)if(a!==b&&on(a,b))
   for(let c=b+1;c<n;c++)if(c!==a&&on(a,c)&&!on(b,c)){
    let [i,u]=find(I[a][b]),[j,w]=find(I[a][c]),h=+((a>b)!==(a>c));
    if(i===j){if((u^w)!==h)return true;}else{z[i]=j;v[i]=u^w^h;}
   }
  return false;
 }
 const masks=Array(1<<C.length).fill(0n);let quick=0;
 for(let s=1;s<masks.length;s++){
  let j=31-Math.clz32(s&-s),f=masks[s]=masks[s^(s&-s)]|C[j].m;
  if(C.some(x=>(x.a&f)===x.m||(x.a&(F^f))===x.m)){quick++;continue;}
  if(!bad(f)&&!bad(F^f))throw Error("unresolved union "+n+" "+s);
 }
 return {n,reads:N-C.length-1,unions:masks.length-1,quick};
}
console.log(D.map(certify));

```
