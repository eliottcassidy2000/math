# Erdős #151: one-high-page fresh receivers reduce to six odd-wheel link shapes

This extends the [complete two-page receiver exclusion](https://github.com/eliottcassidy2000/math/commit/d514e3a295e94993e6010082a8115d4ad0d8ebd0) using the [352 frozen transfer charts](https://github.com/eliottcassidy2000/math/commit/1253b711fd0b1e7e4fcd51c4084406131b752765), and is compatible with the [large high-page cut-solvable compiler](https://github.com/eliottcassidy2000/math/commit/b2d4b95f2305482d958517346170806a43e1fd45). Retain named colors, degree-nine physical cap, and the fresh receiver assumption as before. Remove the central module and the previous hub z. The receiver h link has at most 8 vertices; all its spokes are free and all link edges frozen.

## Two useful universal physical constraints

The forbidden bank of every one of the 352 transfer rows is complement-free: it never contains both a word and its bitwise complement. This follows directly from the [earlier replay and actual bad masks](https://github.com/eliottcassidy2000/math/commit/d514e3a295e94993e6010082a8115d4ad0d8ebd0). Consequently any bipartite reduced receiver link repairs: a proper two-coloring of its sites and its complement give two feasible spoke assignments for *every* frozen link signing, and at least one projected word escapes. This holds no matter how many high-degree sites the bipartite link has.

Moreover every set P of marked receiver spokes (common neighbors of h and z before deletion) is independent, not just the last exceptional triple in the previous note. If two of these neighbors were adjacent, they plus the adjacent h,z would form a K4. We impose this exact marked independence in all tests below.

## One high page site

Suppose the reduced triangle-free receiver link has exactly one vertex of degree at least three. Its connected component consists of a hub with a number of disjoint attached paths (arms) and cycles sharing just that hub (petals). To prove this, delete the hub. Each remaining connected component has maximum degree two; one with a hub neighbor is a path and attaches at one or both endpoints (isolated singleton attaches once). Two endpoint attachments make a petal, whose path has at least three vertices by triangle-freeness. Components not containing the hub are ordinary paths and cycles of length at least four.

Enumerate the sorted arm/petal sizes, the other components, and all frozen edge colors. The numbers of link types on n=4,5,6,7,8 vertices are 1,4,12,30,67: 114 total, with 10,936 signed-link inputs. In each, project the feasible spoke assignments to every independent ordered mark set of size 2,3,4. Compare with every forbidden word-bank mask from the previous replay.

Only six unsigned types can possibly trap even a single bank, and none have fewer than seven reduced vertices. The six are:

* C5 with an attached path of length 2 (seven vertices);
* the preceding shape plus one isolated vertex;
* C5 with attached paths of lengths 1 and 2;
* C7 with an attached path of length 1;
* C5 with an attached path of length 3;
* C4 and C5 meeting solely at their hub.

Each fits some forbidden bank on an abstract independent port set; we do not assert that its full host embedding exists. Across the signed graphs and ordered independent mark sets there are 304 contained-bank instances, with counts by ordered mask as shown below. Only 128 of the original 352 transfer rows have a bad mask that can contain any of these one-high banks; the other 224 are excluded even before checking their physical exterior degrees. All six survivors contain an odd wheel rooted at the fresh receiver h, with the odd cycle passing through the unique high-degree spoke.

Of the 304 instances, 60 have full h-link maximum degree three after restoring z (which has exactly the marked P neighbors in that link); the other 244 have full maximum degree four. Under a three-page cap these 60 survivors all have three marked spokes, use bad mask 42 or 84, and give only C5+length-2 arm (with or without an isolate), C7+length-1 arm, or C5+length-3 arm. Thus even without a new global exclusion of four-page edges there is a precise boundary atlas.

## Replay

This is independent of any random graph sampling. Mark-bank masks correspond to the displayed chart calculation in the [previous proof](https://github.com/eliottcassidy2000/math/commit/d514e3a295e94993e6010082a8115d4ad0d8ebd0). A path of length l attached to the hub uses l additional vertices. A petal with l additional vertices is a cycle of length l+1. The local degree count at the hub is the sum of 1 for each arm and 2 for each petal.

```js
const bads={
2:[2,4],
3:[2,4,8,10,16,32,34,42,64,68,80,84],
4:[32,34,64,68,96,512,514,546,1024,1028,1092,1536,8224,8704,8736,16448,17408,17472]
};
function components(n,min=1,branch=false){
 let R=[];if(!n)return [[]];
 for(let l=min;l<=n;l++)for(let t of l>=(branch?3:4)?[0,1]:[0])
 for(let T of components(n-l,l,branch)){
  if(T.length&&T[0][0]===l&&T[0][1]<t)continue;
  R.push([[l,t],...T])
 }return R;
}
function links(n){
 let R=[];
 for(let h=3;h<=n-1;h++)for(let B of components(h,1,true))
 if(B.reduce((r,[l,t])=>r+1+t,0)>=3)
 for(let C of components(n-1-h)){
  let E=[],q=1;
  for(let [l,t] of B){
   E.push([0,q]);for(let j=0;j<l-1;j++)E.push([q+j,q+j+1]);
   if(t)E.push([q+l-1,0]);q+=l;
  }
  for(let [l,t] of C){
   for(let j=0;j<l-1;j++)E.push([q+j,q+j+1]);
   if(t)E.push([q+l-1,q]);q+=l;
  }R.push({B,C,E})
 }return R;
}
function perms(A){return A.length?A.flatMap((x,i)=>perms(A.filter((_,j)=>i!==j)).map(P=>[x,...P])):[[]]}
function subs(n,k){let R=[];function f(A,i){if(A.length===k){R.push(A);return}
 for(let a=i;a<n;a++)f([...A,a],a+1)}f([],0);return R}
let tc=0,pc=0,fc=0,cap={},shape={},by={},typ={};
for(let n=4;n<=8;n++)for(let G of links(n)){
 tc++;typ[n]=(typ[n]||0)+1;let {E,B,C}=G,degree=Array(n).fill(0);
 for(let [u,v] of E){degree[u]++;degree[v]++}
 let marks={};
 for(let k=2;k<=4;k++)marks[k]=subs(n,k).filter(A=>E.every(([u,v])=>!A.includes(u)||!A.includes(v)));
 for(let c=0;c<1<<E.length;c++){
  pc++;let X=[];
  for(let x=0;x<1<<n;x++)if(E.every(([u,v],i)=>
   !((x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1))))X.push(x);
  if(!X.length)throw Error("uncolored");
  for(let k=2;k<=4;k++)for(let A of marks[k]){
   let M=0;for(let x of X)M|=1<<A.reduce((r,v,i)=>r|((x>>v&1)<<i),0);
   if(M.toString(2).replaceAll("0","").length>3)continue;
   for(let P of perms([...Array(k).keys()])){
    let p=0;for(let w=0;w<1<<k;w++)if(M>>w&1)
     p|=1<<P.reduce((r,v,i)=>r|((w>>v&1)<<i),0);
    for(let bad of bads[k])if((p&bad)===p){
     fc++;let K=k+":"+bad;by[K]=(by[K]||0)+1;
     let d=Math.max(k,...degree.map((a,i)=>a+(A.includes(i)?1:0)));
     cap[d]=(cap[d]||0)+1;
     let key=JSON.stringify([B,C]);shape[key]=(shape[key]||0)+1;
    }
   }
  }
 }
}
console.log({tc,pc,fc,cap,shape,by,typ});
if(tc!==114||pc!==10936||fc!==304||cap[3]!==60||
 cap[4]!==244||Object.keys(shape).length!==6)throw Error("mismatch");
```

This calculation is a complete necessary screen for at most one high-degree link site, not a proof of insufficiency for the six surviving shapes. Actual higher-degree receivers, and the feasibility of connecting the six shapes to the original collar without exceeding physical degrees, remain open here.
