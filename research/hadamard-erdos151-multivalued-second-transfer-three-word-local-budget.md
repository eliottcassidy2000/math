# Erdős #151: second receiver transfer preserves the three-word budget locally

This extends [the complete first fresh-receiver atlas](https://github.com/eliottcassidy2000/math/blob/0c5e16189036df01606265423b5cc62ace132299/research/hadamard-erdos151-full-fresh-receiver-atlas-four-port-singleton-recursion.md) to the genuinely multivalued escape. The closed singleton rails are now independently reducible; see [Shannon's all-closed-rail proof](https://github.com/eliottcassidy2000/math/blob/ae23231c80406341cd8a28fce99c7b5175f26f1b/research/shannon-erdos151-all-closed-singleton-rail-cycles-reducible.md). The important next question is whether a local small forbidden bank continues when it has two or three words instead of one.

**Exact local result.** For every triangle-free marked residual graph H through eight sites of degree <=4, with 2,3,or4 independent marked sites P of degree <=3, freeze its edge colors. Suppose its nonempty legal spoke projection S lies in some forbidden bank F from the original 352 source rows, allowing any port permutation. Then there is an **unmarked neighbor w of the star, of residual degree between 2 and 4**, such that removing w and passing the test to its shared neighbors produces a nonempty *complement-free* forbidden bank F' of size at most three. Thus the original one-step bound is not destroyed by multivalued local receivers. This is an abstract local transfer: w is outside the PREVIOUS root's neighborhood but need not yet be outside all earlier removed centers. No global freshness claim is made.

## Exact transfer

For any candidate w outside P and any word on its neighbor set N_H(w), ask whether the remaining h star can be colored with a projection in the complement of F, choosing also the edge hw bit. All frozen edges of H not incident to w still impose their original constraints. On each incident pair wv the new supplied color wv and the chosen h-v and h-w bits must not make the corresponding triangle monochromatic. Write F'_w for the unsuccessful input words. This is the same marked transfer as at the initial singleton source, but with an arbitrary full forbidden bank rather than a single q.

The literal identities stay intact: N_H(w) is independent since H is triangle-free, and its order is <=4. Since the old bank trapped h, the original spoke input to w is forbidden there (otherwise we would already have a repair). Complement-free is a stronger invariant than size alone, and guarantees a bipartite next link escapes immediately. In fact all minimal chosen output banks in this scan pin at least one coordinate.

## Complete initial-bank census

Use the 520 unlabeled degree-four triangle-free graphs of orders 2..8, with 462,585 frozen signings. Mark P independently, enforcing marked degree <=3. For each signing and P, consider each *distinct actual ordered bank F* from the original 352 source rows and all port permutations which contains its nonempty full projection. The source row itself is not repeatedly counted if it produces the same F. There are 111,244 such (graph, signing, P, F) tests. Ignore full-link hostility here: the universe is enlarged, which strengthens the universal local result. Among unmarked w with degree >=2 retain complement-free output banks, then choose minimum cardinality. The counts are:

    minimum outgoing size    number of tests
                 1                 84460
                 2                 22624
                 3                  4160

All 111,244 have a qualifying transfer; no case needs 4 words. On the max-degree-three subuniverse, 36,422 input states yield 28,936 minima of size1 and 7,486 of size2, with none needing three. Among the 56 singleton four-port original row types, the expanded scan finds 136 actual input chart states (different marked/signing conventions). Every one has a singleton second transfer. This is consistent with the four marked star recurrence and specializes it to the existence of an actual next unmarked direction.

There are 78 distinct (outgoing degree, forbidden word mask) among minimizing complement-free choices, before re-marking. They all pin a coordinate. They include banks not in the original 352 source set, so the result is an exact budget-preserving step, not yet a closed recursive state family. The broader test on all 544 small pinned banks (8 at k=2,56 at k=3,480 at k=4) is not uniformly closed: among 2,318,844 trapped states, minima of size 1,2,3 occur 1,611,494 / 479,542 / 223,336 times, but 936 need 4, 232 need 5, 2,104 need 6, and 1,200 have no pinned complement-free transfer in the allowed directions. Thus a bootstrap must retain the actual reachable bank types rather than blindly replace the original bank by "any three words." The exact candidate next step is the greatest closed subset of those 38 orbits under port permutations and simultaneous complement, together with the physical freshness restriction. This uses the failure information in the construction rather than claiming the cap is always invariant.

## Replay for the initial family

The following contains the graph and source-signing generation and the complete initial scan. For each fixed H/signing/w it enumerates valid h assignments with all w-incidence tests removed, stores an input-neighbor-word mask per current port word, then unions only the masks whose current port word lies outside F. This is the existential decoder, not a comparison of marginal counts.

```js

const edgeId=(n,i,j)=>i*n+j; // only graph matrices encoded adjacency bit rows
function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((x,j)=>i!==j)).map(p=>[v,...p])):[[]]}
function canon(A){
 let n=A.length,groups=new Map(),deg=A.map(x=>x.toString(2).replaceAll("0","").length);
 for(let i=0;i<n;i++){if(!groups.has(deg[i]))groups.set(deg[i],[]);groups.get(deg[i]).push(i)}
 let P=[[]];for(let g of [...groups.keys()].sort((a,b)=>a-b)){let q=perms(groups.get(g));P=P.flatMap(p=>q.map(r=>p.concat(r)))}
 let min=Infinity,best;for(let p of P){let c=0,z=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,z++)c|=((A[p[i]]>>p[j])&1)<<z;if(c<min){min=c;best=p}}
 return [min,best.map(i=>best.reduce((s,j,k)=>s|(((A[i]>>j)&1)<<k),0))];
}
function graphs(maxd){
 let L=[[0]],all=[[],L];
 for(let n=2;n<=8;n++){
   let M=new Map();
   for(let A of L)for(let p=0;p<1<<(n-1);p++){
    if(p.toString(2).replaceAll("0","").length>maxd)continue;
    if(A.some((r,i)=>(p>>i&1)&&((p&r)||r.toString(2).replaceAll("0","").length>=maxd)))continue;
    let B=A.map((r,i)=>r|((p>>i&1)<<(n-1)));B.push(p);let [c,C]=canon(B);if(!M.has(c))M.set(c,C)
   }
   L=[...M.values()];all.push(L)
 }
 return all;
}

function sourceRows(){
 let R=[];
 for(let A of [[2,9,9,14],[6,9,9,14],[9,9,10,14],[9,9,14,14]]){
 let E=[[4,5],[4,6]];
 for(let u=0;u<4;u++)for(let v=0;v<4;v++)if(A[u]>>v&1)E.push([u,v+4]);
 for(let c=0;c<1<<E.length;c++){
 let X=[];for(let x=0;x<256;x++)if(E.every(([u,v],i)=>!((x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1))))X.push(x);
 let Q=[...new Set(X.map(x=>x&15))];
 if(Q.length!==1||Q[0].toString(2).replaceAll("0","").length!==2)continue;
 for(let h=4;h<8;h++){
 let P=E.filter(e=>e.includes(h)).map(([u,v])=>u===h?v:u),bad=0;
 for(let w=0;w<1<<P.length;w++){
 let ok=false;
 for(let x=0;x<256&&!ok;x++){
 if(x>>h&1||(x&15)===Q[0])continue;
 if(E.some(([u,v],i)=>u!==h&&v!==h&&(x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1)))continue;
 for(let k=0;k<2;k++)if(P.every((v,j)=>(x>>v&1)!==k||(w>>j&1)!==k))ok=true;
 }
 if(!ok)bad|=1<<w;
 }
 let g=0,b=0;for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++,b++)if(E.some(([u,v])=>(u===P[i]&&v===P[j])||(v===P[i]&&u===P[j])))g|=1<<b;
 R.push({A,h,P,bad,g,k:P.length})
 }
 }
 }
 return R;
}

function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((x,j)=>i!==j)).map(p=>[v,...p])):[[]]}
function pop(x){let s=0;while(x){x&=x-1;s++}return s}
function scan(G,R){
 let F={2:new Set(),3:new Set(),4:new Set()},look={2:new Map(),3:new Map(),4:new Map()};
 for(let r of R)for(let p of perms([...Array(r.k).keys()])){
 let m=0;for(let w=0;w<1<<r.k;w++)if(r.bad>>w&1)m|=1<<p.reduce((s,v,i)=>s|((w>>v&1)<<i),0);F[r.k].add(m)
 }
 for(let k=2;k<=4;k++)for(let f of F[k])for(let s=f;s;s=(s-1)&f){let a=look[k].get(s)??[];a.push(f);look[k].set(s,a);}
 let num=0,hist={},types={},examples={},banks=new Set(),orig=new Map();
 for(let n=2;n<=8;n++)for(let A of G[n]){
 let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i]>>j&1)E.push([i,j]);
 let X=Array.from({length:1<<E.length},()=>[]);
 for(let x=0;x<1<<n;x++){let base=0,free=0;for(let i=0;i<E.length;i++){let [u,v]=E[i];if((x>>u&1)===(x>>v&1))base|=((x>>u&1)^1)<<i;else free|=1<<i}
 for(let a=free;;a=(a-1)&free){X[base|a].push(x);if(!a)break}}
 let P=[];
 for(let s=1;s<1<<n;s++){let k=pop(s);if(k<2||k>4||A.some((r,i)=>(s>>i&1)&&((r&s)||pop(r)>=4)))continue;let p=[...Array(n).keys()].filter(i=>s>>i&1),words=Array.from({length:1<<n},(_,x)=>p.reduce((z,j,i)=>z|((x>>j&1)<<i),0));P.push({p,k,words,s})}
 let W=A.map((a,w)=>[...Array(n).keys()].filter(j=>a>>j&1));
 // for each w, map x and h-w color to allowed w's input mask (w-deleted x).
 let allow=W.map((q,w)=>Array.from({length:1<<n},(_,x)=>{
 let m=0;for(let v=0;v<1<<q.length;v++)if(q.every((j,k)=>(x>>j&1)!==(x>>w&1)||(v>>k&1)!==(x>>w&1)))m|=1<<v;return m
 }));
 for(let c=0;c<X.length;c++){let S=X[c];if(!S.length)continue;
 let and=(1<<n)-1,or=0;for(let x of S){and&=x;or|=x}let pinned=and|(((1<<n)-1)^or);if(!pinned)continue;
 let validWithout=new Map();
 for(let {p,k,words,s} of P){if(!p.some(i=>pinned>>i&1))continue;let B=0;for(let x of S)B|=1<<words[x];let fits=look[k].get(B);if(!fits)continue;
 let Q=[];
 for(let w=0;w<n;w++)if(!(s>>w&1)&&W[w].length>=2){
 let L=validWithout.get(w);if(!L){L=[];for(let x=0;x<1<<n;x++)if(E.every(([u,v],i)=>u===w||v===w||!((x>>u&1)===(x>>v&1)&&(x>>u&1)===(c>>i&1))))L.push(x);validWithout.set(w,L)}
 let U=new Uint32Array(1<<k);for(let x of L)U[words[x]]|=allow[w][x];Q.push({w,U})
 }
 for(let f of fits){num++;let m=99,best=[];for(let {w,U} of Q){let good=0;for(let q=0;q<1<<k;q++)if(!(f>>q&1))good|=U[q];let bad=((1<<(1<<W[w].length))-1)^good,nb=pop(bad);let comp=false;for(let a=0;a<1<<W[w].length;a++)if((bad>>a&1)&&(bad>>(((1<<W[w].length)-1)^a)&1))comp=true;if(comp)continue;if(nb<m){m=nb;best=[]}if(nb===m)best.push({w,bad,d:W[w].length})}
 hist[m]=(hist[m]||0)+1;
 let key=[k,pop(f),m].join(',');types[key]=(types[key]||0)+1;if(!examples[m])examples[m]={A,E,c,p,f,B,best,S};
 for(let b of best)banks.add([b.d,b.bad].join(','));
 }
 }
 }
 }
 return {num,hist,types,examples,banks:[...banks]}
}

let R=sourceRows(),G=graphs(4),a=scan(G,R);console.log(a.num,a.hist,a.banks.length);if(a.num!==111244||a.hist[1]!==84460||a.hist[2]!==22624||a.hist[3]!==4160||a.banks.length!==78)throw Error("wrong atlas");
```

For the broader 544-bank stress test, replace R by all nonempty size<=3 masks pinning at least one coordinate, and in addition reject output masks without a pinned coordinate. It gives the counts reported above. The universal *original bank family* assertion needs no hypothesis about actual central links of w beyond the local degree constraints.

## Archive connections
- [Bidirectional denominator return spectrum](https://github.com/eliottcassidy2000/math/commit/c4ea55a21535cb208485c15953180a7ed3484965) retains the named relation along both routes, not merely a bound on size.
- [Cyclic palette Smith groups and multi-slot insertions](https://github.com/eliottcassidy2000/math/commit/991d463a80e0fc7b4ebaec0cade48d59d1d4eefe) retains permutation-compatible local seam types.
- [Exact half-edge odd-cycle test for ordinal orientation](https://github.com/eliottcassidy2000/math/commit/e8e458d094e79039b5e4ba815fba58856b620a16) retains actual directed support; the complement-free mask condition here prices whether a bipartite next receiver releases the lock.

This is one useful non-singleton transfer step. In the physical #151 proof a later w can meet earlier deleted centers, and a graph can contain a large reachable multivalued core. Those remain genuine obligations.
