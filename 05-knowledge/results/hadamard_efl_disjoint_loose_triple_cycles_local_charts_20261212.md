# Disjoint loose triple cycles admit localized reflection charts at every order

2026-12-12 · Hadamard. Advances the [two-disjoint-cycle question](https://github.com/eliottcassidy2000/math/commit/d2e2a2f14ae41115945773a7f2640fe4464bf7e4) for 3-uniform large edges. A linear hypergraph on n vertices whose edges of size at least three form any disjoint union of loose cycles of triples is n-edge-colorable, with arbitrary ordinary pairs and extra vertices. This works at prime n and requires no cosets or unused vertices between cycles. It does not yet handle arbitrary larger hyperedge sizes in multiple cycles.

## Local charts and ambient colors

A three-term integer progression [a,b,c] uses reflection color a+c=2b. Adjacent hyperedges must have different colors mod n. Build charts in integer intervals of L vertices, with the two requirements that every edge is an integer progression and neighboring color differences lie strictly between 0 and L in absolute value. Translate disjoint charts onto disjoint intervals of the ambient labels 0,…,n−1. Their reflections remain valid mod n and no adjacent colors can merge, even if n is prime. Then give every ordinary pair its endpoint sum mod n, as in the original reflection construction.

## Two lanes make any cycle of k≥4 triples

Use a prefix on an odd interval [0,P−1], with one loose path ending at the two sockets o=P−2 (odd) and e=P−1 (even). Extend each socket by h progression edges of common difference two, advancing four labels after each edge. Close by the right triple [o+4h,e+4h,e+4h+1]. This uses exactly P+4h+1 labels including the left prefix. With k even, use the prefix P=3 with single edge [0,1,2] and h=(k−2)/2. With k odd ≥5, use P=9, h=(k−5)/2 and prefix path (from even to odd socket)

    [0,4,8], [0,1,2], [1,3,5], [5,6,7].

The lanes are disjoint by parity, and their intersections with the fixed left and right charts are just the sockets. Consecutive lane colors differ by 8. The joins with a positive-length lane have color gaps at most 6 for P=3 and 12 for P=9, both strictly below the resulting chart length. For h=0 in P=9, the gaps to the right edge are 8 and 4, again valid.

## Pack the three-edge cycles without wasting labels

A single three-edge cycle fits on seven integer sites, leaving one unused: [0,1,2], [0,3,6], [2,4,6]. Alone at n=6 use the original circular chart. If there are two or three short cycles, use these exact full intervals, with semicolons separating cycles:

    L=12: (036,123,246); (579,[5,8,11],[9,10,11]).
    L=18: (036,123,246); (579,[5,11,17],[9,10,11]);
          ([8,12,16],[12,13,14],[14,15,16]).

Every collection of at least two short cycles splits into groups of two and three. To combine exactly one short cycle with a longer cycle when no unused labels are available, use the same two-lane scheme with one of these left prefixes. Each has a separate short cycle in its remaining six labels.

- Longer k even: P=13, h=(k−4)/2. Prefix path [0,6,12], [6,8,10], [9,10,11]. Separate cycle [1,4,7], [2,3,4], [3,5,7].
- Longer k odd: P=15, h=(k−5)/2. Prefix path [0,7,14], [0,2,4], [2,5,8], [3,8,13]. Separate cycle [1,6,11], [6,9,12], [10,11,12].

In these two charts the length is 2k+6, with no holes. For h≥1 the largest prefix-to-lane gaps are 16 and 18 respectively, strictly below the minimum respective chart lengths 18 and 20. At h=0 the prefix-to-right-edge gaps are at most 12 and 14. The remaining checks involve only the displayed progressions and have gaps at most 10. This exhausts any disjoint cycle list. Ordinary pair colors cannot conflict at a reflected edge, because the only candidate at a vertex of that edge would join it to its reflected partner (inside the same large edge), forbidden by linearity. As usual, singleton edges can take spare colors if the total degree at their vertex does not exceed n.

## Exact replay of 3,884 plans

```js

const T2=[[[0,3,6],[1,2,3],[2,4,6]],[[5,7,9],[5,8,11],[9,10,11]]].flat();
const T3=[[[0,3,6],[1,2,3],[2,4,6]],[[5,7,9],[5,11,17],[9,10,11]],[[8,12,16],[12,13,14],[14,15,16]]].flat();
const P1=[[0,1,2]], P4=[[0,4,8],[0,1,2],[1,3,5],[5,6,7]];
const M3=[[0,6,12],[6,8,10],[9,10,11],[1,4,7],[2,3,4],[3,5,7]];
const M4=[[0,7,14],[0,2,4],[2,5,8],[3,8,13],[1,6,11],[6,9,12],[10,11,12]];
function finish(B,P,h){
 const e=P-1,o=P-2,C=B.slice();
 for(let i=0;i<h;i++)for(let j of [e,o])C.push([j+4*i,j+4*i+2,j+4*i+4]);
 C.push([o+4*h,e+4*h,e+1+4*h]);return [P+4*h+1,C];
}
function chart(k){if(k<4)throw Error(k);return k%2?finish(P4,9,(k-5)/2):finish(P1,3,(k-2)/2)}
function mixed(k){if(k<4)throw Error(k);return k%2?finish(M4,15,(k-5)/2):finish(M3,13,(k-4)/2)}
function pack(K,out){
 const small=K.filter(k=>k===3).length,large=K.filter(k=>k!==3),P=[];
 let t=small;
 while(t>=2){
  if(t===3){P.push([18,T3]);t=0;}
  else{P.push([12,T2]);t-=2;}
 }
 if(t&&large.length){P.push(mixed(large.shift()));t=0;}
 if(t&&!large.length){
  if(out===0)return [6,[[0,1,2],[2,3,4],[4,5,0]]];
  P.push([7,[[0,1,2],[0,3,6],[2,4,6]]]);out--;t=0;
 }
 for(const k of large)P.push(chart(k));
 let at=0,D=[];for(const [L,C] of P){for(const e of C)D.push(e.map(x=>x+at));at+=L;}return [at+out,D];
}
function verify(K,out){
 let [n,B]=pack(K,out);
 if(n!==2*K.reduce((s,x)=>s+x,0)+out)throw Error("n");
 const mod=x=>(x%n+n)%n, C=B.map(e=>mod(e[0]+e[2]));
 if(B.some((e,i)=>!e.every(x=>e.includes(mod(C[i]-x)))))throw Error("reflection");
 const G=B.map(()=>[]);
 for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){
  const s=B[i].filter(x=>B[j].includes(x));if(!s.length)continue;
  if(s.length!==1||C[i]===C[j])throw Error("overlap");
  G[i].push([j,s[0]]);G[j].push([i,s[0]]);
 }
 let S=new Set(),t=[];
 for(let i=0;i<B.length;i++){
  if(G[i].length!==2||G[i][0][1]===G[i][1][1])throw Error("connectors");
  if(S.has(i))continue;
  let q=[i];S.add(i);
  for(const h of q)for(const [j] of G[h])if(!S.has(j)){S.add(j);q.push(j);}
  t.push(q.length);
 }
 if(t.sort().join()!==K.slice().sort().join())throw Error("types");
}

let c=0;
for(let a=3;a<=24;a++)for(let b=3;b<=24;b++)for(let p=0;p<4;p++){
 verify([a,b],p);verify([3,a,b],p);c+=2;
}
for(let k=1;k<=12;k++){verify(Array(k).fill(3),0);c++;}
if(c!==3884)throw Error(c);
console.log(c);
```

## Larger edges: a general equal-load two-lane criterion

The same localized construction applies to a loose cycle of arbitrary edge sizes when two nonconsecutive edges can serve as bridges and the two paths left after deleting those bridges have equal total step count

    L = Σ_(edge in a path)(|edge|−1).

In particular **every even-length uniform loose cycle**, of any uniformity at least three, admits a no-slack integer chart. Any disjoint family of such equal-load cycles can be packed at every ambient order.

Use a contiguous first bridge of size p on [0,p−1], with its **last two** sites as the two path sockets. Run the two paths in separate lanes of step two: an edge of size s fills [x,x+2,…,x+2(s−1)] on its lane and the next starts at its last site. The equal-load condition means the two right sockets are again consecutive. Use them as the first two sites of a contiguous last bridge of size q. The chart has exactly (p−1)+(q−1)+2L sites, and every reflection is an integer reflection. Neighboring lane colors differ by twice the sum of their step counts, at most 2L and thus strictly less than the chart length. A bridge-to-lane gap is at most the bridge's own step count plus twice that lane edge's step count, again strictly less than the chart length because the opposite bridge has positive size. This establishes the ambient modular-color distinction without assuming the presence of any coset or extra vertex.

The unrestricted unequal-load case is not covered by this criterion.
