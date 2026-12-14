# The exact distance-four budget for modular spectral repair

Suppose the registered spectral atlas of an n×n binary matrix is intact modulo 2, with even n. A fixed bank of entry reads tolerating one wrong reply plus one known erasure (or three known erasures) needs exactly
```
2n + 2 ceil((n+2)/3)
```
reads, even allowing repeats. Distinct entries suffice for every n≥4; at n=2 repetitions are necessary. This is the even-cut problem, not the balanced-cut problem for exact integer spectra.

This extends [Weil's distance-three classification](https://github.com/eliottcassidy2000/math/commit/a8ed3e3c3dc684c91d66f43764e4529d0b70ebb3). We use its difference characterization: every nonzero binary row-plus-column gauge indexed by a proper nonempty even set of row and column labels is a possible same-atlas difference. Its Hamming weight on the marked entries is exactly the number of edges crossing that cut, with multiplicity if a cell is repeated. Thus require distance four on every even cut.

## Upper bound: subdivide a four-edge-connected skeleton

Let H=ceil((n+2)/3); for n≥6 split a 4-regular 4-edge-connected skeleton on 2H vertices into equal parts with g=6H−2n crossings. The three possible g values are 4,6,8. Subdivide once each within-part edge, never a crossing edge. Color each inserted vertex opposite its part. Each final shore has H+(2H−g/2)=n sites, and the number of reads is 8H−g=2n+2H. A cut that separates old skeleton vertices crosses at least four distinct original edges, each supplying at least one marked crossing. An even cut not separating them consists, up to complement, only of inserted vertices. Those are independent and degree two, so any such nonempty even cut costs at least four.

* For g=6 use the square of the 2H-cycle and take consecutive halves. For g=8 use the same square and take alternating runs with sizes 1,1,H−1,H−1 in the two colors, so each color occurs H times. With T cyclic boundary transitions and A adjacent pairs of boundary transitions, the crossing count is 3T−2A: distance-one edges contribute T, distance-two edges contribute 2T−2A. The square is 4-edge-connected: T≥4 already suffices; T=2 has at least two distance-two crossings.
* For g=4, take two squares of (H+1)-cycles, remove one vertex from each, and match their four dangling edges. Here H≥4. Splitting both fragments costs at least two internal edges in each (place its deleted vertex on the side with more contacts in the original graph). Splitting one fragment costs at least four counting the crossing links to the intact fragment. A cut separating both intact fragments costs four. All resulting edges are simple.
* At n=4, K_(4,4) minus a perfect matching has distance four: each two-site cut crosses at least four, and any four-site shore has at most four internal edges. At n=2 double each of the four edges for eight reads; the two opposite-pair sums must each be at least four, proving optimality there.

## Lower bound: a constant-size compressed graph

Write m for the number of reads. Any proposed bank strictly below the formula has m<3n for even n≥4. There can be no isolated vertex, since all others would then have degree at least four. There can be no leaf, since all others would have degree at least three and the leaf's neighbor at least five. Both facts follow from the even two-site cuts, and each would force m≥3n. Hence all degrees are at least two. In fact at least two vertices have degree two, since at most one would imply 2m≥6n−1.

Let l,t,h be the counts of degrees two, three, and at least four. Let s denote total excess above four on the high vertices. A degree-two site can meet only high vertices, since a pair of adjacent vertices of degrees two and at most three would have fewer than four crossings. Thus 2l≤4h+s. Together with l+t+h=2n and 2m=2l+3t+4h+s, this gives
```
m ≥ 8n/3,   t+2s ≤ 6m−16n,   h=m−2n−(t+s)/2 .
```
The unresolved budgets have t+2s≤10, a constant. No two degree-three sites can have parallel edges, since their two-site cut would have size at most two. Their induced graph C is therefore simple, bipartite, and of maximum degree three.

Compress the high rows and degree-two columns into A, and the high columns and degree-two rows into B. Neither is empty: otherwise the degree sums on the two original shores force 2n≤t, impossible here (at n=4 use the bound t≤2). Keep the t degree-three sites individually. For each degree-three row put its remaining 3−deg_C edges to B, and for each degree-three column put its remainder to A. If C has u edges, the A–B multiplicity is g=3m−8n−2t+u−s, by subtracting all low-site incidences. With t_R,t_C degree-three counts and s_R,s_C excesses on the shores, subtracting the shore incidence equations gives
```
2(h_R−h_C)=t_C−t_R−s_R+s_C.
```
Together with h this determines h_R,h_C and the parities of A and B as n+h_R−h_C−t_C and n+h_C−h_R−t_R modulo two.

Every proper nonempty even union of these blocks must have cut at least four. Every odd union must have cut at least two: toggle one degree-two site so as not to create the empty or full set (two such sites are available), increasing the cut by at most two. These are necessary tests even though compression forgets cuts internal to a large block.

There are only five budgets between the elementary lower bound and the upper bound over the three even residues modulo six. Increasing n by six and m by sixteen preserves g, h_R−h_C, t,s and the two block parities. We may ignore all nonnegativity conditions on h_R,h_C,l_R,l_C in the finite test, which only enlarges the search; the only labels used downstream are the two parities. The replay enumerates respectively 1, 5, 3, 2107, and 0 compressed candidates at (n,m)=(6,16),(6,17),(8,22),(8,23),(10,27); in every case none passes all cuts. Thus the upper construction is optimal. For n=4 the same parity class as n=10 applies with m=11. No bootstrapped claim about distances greater than four is made.

## Exact replay

```js
function calc(n,m){const alpha=3*m-8*n,cap=6*m-16*n;const attempts={};let passed=[];
for(let t=0;t<=cap;t++)for(let s=0;t+2*s<=cap;s++){
 if((t+s)%2)continue;
 const H=m-2*n-(t+s)/2;
 for(let tR=0;tR<=t;tR++){let tC=t-tR;
  for(let sR=0;sR<=s;sR++){let sC=s-sR, del=(tC-tR-sR+sC)/2;
   if(!Number.isInteger(del)||(H+del)%2)continue;
   const hR=(H+del)/2,hC=H-hR,lR=n-hR-tR,lC=n-hC-tC;
   
   const parA=(hR+lC)%2,parB=(hC+lR)%2;
   let N=0;
   const d=Array(tC).fill(0),E=[];
   function rec(i,u){if(i===tR){
      const g=alpha-2*t+u-s;if(g<0)return;
      const G=[[0,1,g],...E.map(([r,c])=>[2+r,2+tR+c,1])];
      for(let j=0;j<tR;j++){const k=3-E.filter(e=>e[0]===j).length;if(k)G.push([1,2+j,k]);}
      for(let j=0;j<tC;j++){if(d[j]<3)G.push([0,2+tR+j,3-d[j]]);}
      N++;
      for(let M=1;M<(1<<(t+2))-1;M++){
       let parity=0;for(let j=0;j<t+2;j++)if(M>>j&1)parity^=(j===0?parA:j===1?parB:1);
       let a=0;for(const [i,j,c] of G)if(((M>>i)^(M>>j))&1)a+=c;
       if(a<(parity?2:4))return;
      }
      passed.push([t,s,tR,sR,g,G]);return;
    }
    for(let mask=0;mask<1<<tC;mask++){let v=[];for(let j=0;j<tC;j++)if(mask>>j&1)v.push(j);
     if(v.length>3||v.some(j=>d[j]>=3))continue;
     if(alpha-2*t+u+v.length+3*(tR-i-1)-s<0)continue;
     for(const j of v){d[j]++;E.push([i,j]);}rec(i+1,u+v.length);for(const j of v){d[j]--;E.pop();}
    }
   }rec(0,0);if(N) attempts[[t,s,tR,sR].join(",")]=N;
  }
 }
}
return [Object.values(attempts).reduce((a,b)=>a+b,0),passed.slice(0,6),attempts]
}
for(const [n,m,c] of [[6,16,1],[6,17,5],[8,22,3],[8,23,2107],[10,27,0]]){
  const [seen,passed]=calc(n,m);
  if(seen!==c||passed.length)throw Error([n,m,seen,passed.length]);
}
function build(n){
 const H=Math.ceil((n+2)/3), g=6*H-2*n;
 const square=k=>Array.from({length:k},(_,i)=>[[i,(i+1)%k],[i,(i+2)%k]]).flat();
 let E,group;
 if(g===4){
   const T=square(H+1), internal=T.filter(([i,j])=>i!==H&&j!==H), ends=T.filter(([i,j])=>i===H||j===H).map(([i,j])=>i===H?j:i);
   E=[...internal,...internal.map(([i,j])=>[i+H,j+H]),...ends.map(i=>[i,i+H])];
   group=Array.from({length:2*H},(_,i)=>+(i>=H));
 }else{
   E=square(2*H);group=Array.from({length:2*H},(_,i)=>+(i>=H));
   if(g===8){group[1]=1;group[H]=0;}
 }
 if(E.filter(([i,j])=>group[i]!==group[j]).length!==g)throw Error("cross "+[n,H,g,group]);
 const edges=[];for(const [i,j] of E){if(group[i]!==group[j])edges.push([i,j]);else{const v=group.length;group.push(1-group[i]);edges.push([i,v],[j,v])}}
 return {edges,group};
}
for(let n=6;n<=16;n+=2){
  const {edges:E,group}=build(n), H=Math.ceil((n+2)/3);
  if(E.length!==2*n+2*H||group.length!==2*n||group.reduce((a,b)=>a+b,0)!==n||
     E.some(([i,j])=>group[i]===group[j]))throw Error("construction");
  for(let i=0;i<E.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++){
    const p=Array.from({length:2*n},(_,a)=>a);
    const find=a=>{while(p[a]!==a)a=p[a];return a};
    for(let e=0;e<E.length;e++)if(e!==i&&e!==j&&e!==k){
      const [u,v]=E[e];p[find(u)]=find(v);
    }
    const sizes=new Map();
    for(let u=0;u<2*n;u++){const a=find(u);sizes.set(a,1+(sizes.get(a)??0))}
    if(sizes.size!==1&&(sizes.size!==2||[...sizes.values()].some(s=>s%2===0)))
      throw Error("even cut");
  }
}
```

Deletion of three edges is enough to replay because any cut of size at most three can be destroyed by such a deletion. A graph on even order has no zero even cut exactly when connected or made of two odd components.

## Three historical comparisons

* [March curvature/degree table](https://github.com/eliottcassidy2000/math/blob/e1555a7a060ec8e239badb81b3887109df85417b/04-computation/forbidden_geometry_s116.py): a local incidence budget does not decide global closure. Here the degree budget leaves five candidate cases that require actual cut tests.
* [June arithmetic tournament prism](https://github.com/eliottcassidy2000/math/blob/8d52667213fdebe312d20456c78774c6ec8940ea/05-knowledge/hypotheses/HYP-2447-irreducibility-prime-tournament-prism.md): keep the labels that distinguish the short layers. Here a graph contraction retains parity as a layer label; spectral arithmetic from the prism does not transfer.
* [November Lonely Runner missing-slot test](https://github.com/eliottcassidy2000/math/blob/342f0c8753576b7e7ae4e9d0a20673cdbbc02d53/05-knowledge/results/lrc_prime_grid_missing_slot_20261128/README.md): a simultaneous separating requirement differs from protecting just one special observer. Here all even shores, rather than merely balanced shores, matter; no runner bound follows.
