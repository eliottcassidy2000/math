# Odd square: two marked seams, all relative cycle types through width eleven

Let n=2m+1 and remove the identity matching and a second matching given by a permutation pi. This is the literal named path-layer question, i.e. linear arboricity of the remaining bipartite graph. For widths **3, 5, 7, 9, 11**, the number of layers drops from m+1 to m **if and only if pi has at most m+1 fixed points**. All relative permutations are covered: simultaneous relabeling conjugates pi, so only its cycle type matters.

The [flipped-diagonal argument](https://github.com/eliottcassidy2000/math/commit/5be0268f5e01c1b925ba282e3966853b296e5876) works when the relative permutation has exactly one odd cycle. That sufficient condition is not necessary: already at width five, a single transposition and three fixed points save a layer. The stronger fixed-point criterion is a theorem only at the checked widths.

## Bound valid at all odd widths

With f fixed points, precisely 2n-f different edges are removed. The remainder has 4m²-1+f edges, while m spanning path forests have at most m(2n−1)=4m²+m edges. So f>m+1 makes m layers impossible. The complete square has an m+1-layer construction, and deleting edges never increases that number. Every surviving row has at least n−2 neighbors, which excludes m−1 layers even if f is small.

## Certificate for sufficiency through width eleven

There are 2, 6, 13, 27, 51 cycle types passing the edge count at the respective widths. For 96 of these 99 types a common cyclic labeling suffices. Normalize the first matching to the identity. For each consecutive pair of nonzero shifts (1,2),(3,4),...,(n−2,n−1), the two matchings make one Hamilton cycle because the shift difference is one. The stored labelings place at least one deleted second-matching edge in each cycle. Remove it (and any other edge of the second matching on that cycle), giving a path forest. The three remaining types have explicit Hamilton-cycle decompositions with a deleted edge in every cycle. Their cyclic-construction failure is not a failure of the layer bound.

The *saturated* cases f=m+1 are particularly rigid: equality in the edge count forces every layer to be a spanning path. Its endpoints must collectively use exactly the moved left vertices and moved right vertices, each once, because fixed names have surviving degree 2m and moved names have surviving degree 2m−1. The certificates here establish existence without claiming all legal endpoint pairings are possible.

## Exact verifier (Node.js)

Each hexadecimal string gives the cyclic label at each vertex, with consecutive blocks used for the cycles of pi. A dash points to an explicit cycle-decomposition witness. The verifier enumerates the partitions itself and checks both edges and cuts for every witness.

```js
const labels=[[3,["012","012"]],[5,["01243","01324","01234","01234","01234","01234"]],[7,["0123564","0123546","0123456","0124356","0123456","0123456","0142356","0123465","0123645","0123645","-","0124365","0125346"]],[9,["012347685","012358647","012347658","012365478","012356487","012364578","012364578","012345867","012345867","012345867","012435867","012534678","012345867","012345867","012347568","012346587","013247568","014325678","012346587","012346587","012347568","012345867","012345867","012364578","012346587","012347568","012534678"]],[11,["0123457a896","0123457a968","0123457a689","0123465a789","0123458679a","012345867a9","012354a7689","01234675a89","01234675a89","01234567a89","01234657a89","0125384679a","01234567a89","01234567a98","01234567a89","0123456a789","012345687a9","0123645a789","0142735689a","012345687a9","01234567a89","01234576a89","0123456a789","0123456a789","0123548769a","012345a6978","01235467a89","0125349678a","-","012345697a8","0123456978a","0123465978a","0123459678a","0123459678a","0123459678a","0125374689a","0123475a689","0125346978a","0143275689a","01234657a89","01234657a89","0123475a689","0123475a689","0142735689a","012345a6978","012345a6978","0123649578a","-","0123475a689","0123475a689","0125384679a"]]];
const exceptional=[{"n":7,"type":[3,1,1,1,1],"C":[[7,2,12,4,10,6,9,3,8,5,11,0,13,1],[8,0,9,5,7,4,13,3,11,2,10,1,12,6],[9,1,11,6,7,3,12,0,10,5,13,2,8,4]]},{"n":11,"type":[5,1,1,1,1,1,1],"C":[[11,4,19,2,16,6,21,0,13,8,20,5,12,9,18,3,17,1,15,10,14,7],[12,0,14,1,20,10,17,2,18,4,16,8,21,7,19,9,11,3,13,5,15,6],[15,3,16,7,20,2,12,4,17,9,13,10,11,6,19,0,18,1,21,5,14,8],[14,2,15,9,21,3,12,8,18,10,19,5,11,1,16,0,17,7,13,4,20,6],[13,1,19,3,20,0,15,7,12,10,16,9,14,4,21,2,11,8,17,5,18,6]]},{"n":11,"type":[3,2,1,1,1,1,1,1],"C":[[15,3,18,6,16,1,21,2,12,5,20,7,11,9,14,10,17,8,13,4,19,0],[11,2,18,0,17,9,15,7,16,3,13,5,14,6,19,1,20,4,21,8,12,10],[12,0,20,8,11,6,21,7,19,10,13,9,18,4,16,2,14,1,15,5,17,3],[14,4,11,1,18,8,16,10,20,3,19,5,21,9,12,6,15,2,17,7,13,0],[13,1,17,4,12,7,14,8,15,10,18,5,11,3,21,0,16,9,19,2,20,6]]}];
function chk(v){if(!v)throw Error("certificate failed");}
function* parts(n,max=n,path=[]){
 if(!n){yield path;return;}
 for(let k=Math.min(n,max);k;k--)yield* parts(n-k,k,[...path,k]);
}
const same=(a,b)=>String(a)===String(b);
for(const [n,R] of labels){
 const m=(n-1)/2;
 const types=[...parts(n)].filter(T=>T.filter(x=>x===1).length<=m+1);
 chk(R.length===types.length);
 for(let index=0;index<R.length;index++){
  const T=types[index], pi=[];let b=0;
  for(const k of T){for(let i=0;i<k;i++)pi[b+i]=b+(i+1)%k;b+=k;}
  if(R[index]!=="-"){
   const L=[...R[index]].map(x=>parseInt(x,16));
   chk(L.length===n&&new Set(L).size===n&&L.every(x=>x>=0&&x<n));
   const hit=new Set();
   for(let i=0;i<n;i++){
    const d=(L[pi[i]]-L[i]+n)%n;
    if(d)hit.add((d-1)>>1);
   }
   chk(hit.size===m);
  }else{
   const C=exceptional.find(s=>s.n===n&&same(s.type,T)).C;
   const seen=new Set();
   chk(C.length===m);
   for(const cycle of C){
    chk(cycle.length===2*n&&new Set(cycle).size===2*n);
    chk(cycle.every(x=>x>=0&&x<2*n));
    let hit=false;
    for(let k=0;k<2*n;k++){
     const a=cycle[k], b=cycle[(k+1)%(2*n)], x=Math.min(a,b), y=Math.max(a,b)-n;
     chk(x>=0&&x<n&&y>=0&&y<n&&x!==y&&!seen.has(x*n+y));
     seen.add(x*n+y);
     hit ||= pi[x]===y;
    }
    chk(hit);
   }
   chk(seen.size===n*(n-1));
  }
 }
 console.log(n,types.length);
}
```
