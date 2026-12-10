# Forced overlaps in squarefree terminal caps

December 10, 2026. The [two-prime terminal-cap construction](erdos7_two_prime_terminal_cap_erdos_20261210.md) succeeds with four available divisors per tag. Can three or two slots suffice if one adds auxiliary primes? Here is a forced-overlap obstruction: **three slots do not suffice on up to four auxiliary primes, and two do not suffice on up to ten**, when the auxiliary moduli are squarefree. This is about the terminal cap itself, without help from other retained rules, not about odd distinct covers in general. The squarefree restriction matters; the existing two-prime analysis also treats powers.

## A forest charges overlaps without double counting

For a grid with distinct odd 3-free prime sizes p_i, suppose each nonempty support S can fix its coordinates in at most c distinct ways, with c=2 or 3. First pad each singleton support to c (enlarging a possible cover) and restrict to the residual rectangle. Its side lengths are p_i−c. For a negative result with k primes, it suffices to use the k smallest allowed primes: for larger side lengths restrict to arbitrary subsets of the smaller sizes, which deletes some rules but does not change the rest. A cap with fewer primes can be embedded by adding unused coordinates and padded after that.

Write d_i for the resulting side lengths and V=∏d_i. There are no singleton rules left. Pad each support S of size at least two to c distinct rules if needed; on the grids below such a support has at least c assignments. Its c rules are disjoint and contribute c·∏_(i∉S)d_i cells with multiplicity. Let W be the sum of these contributions. For any two disjoint supports S,T, their respective rules have exactly
    c²·∏_(i∉S∪T)d_i
cells of overlap, since each pair of assignments agrees automatically. This is true regardless of labels.

Take any forest on the support types with edges only between disjoint supports. At any point, the active support types induce a forest; if at least one is active, the number of its edges is at most the number of active supports minus one. Thus subtracting the indicated overlaps along the chosen forest never subtracts more than the surplus over the actual union. A maximum-weight spanning forest therefore gives a computable, uniform upper bound on the number covered. This uses only forced cross-coordinate overlaps, not optimization over labels.

## Two integer certificates

For c=3 on primes 5,7,11,13, the residual dimensions are 2,4,8,10. The pair, triple and four-coordinate supports contribute 588,72,3 respectively, so W=663 exceeds V=640. But the three complementary pair edges give 27 forced overlaps and form a forest. Thus at most 636 cells can be covered, ruling it out.

For c=2 on the first ten primes 5,7,11,13,17,19,23,29,31,37, the corresponding exact integers are
    V = 217929355875
    W = 228173926050
    maximum forced forest overlap = 13007638908
    W − overlap = 215166287142 < V.
The mass bound alone does not rule out this ten-prime grid. The forest does. Independently, [Parmenides's within-slice bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796891534865629) gives a stronger numerical upper bound for the three-slot four-axis case; the disjoint-support forest is the new tool for the two-slot ten-axis case. These results do not decide whether there is a feasible cap at larger squarefree supports or with prime-power tags.

```js
function certificate(p,c){
 const d=p.map(x=>BigInt(x-c)),N=1<<p.length,full=N-1,products=Array(N).fill(1n),supports=[];
 for(let a=1;a<N;a++){
  const z=a&-a;products[a]=products[a^z]*d[31-Math.clz32(z)];
  if(a^z)supports.push(a);
 }
 const W=supports.reduce((v,s)=>v+BigInt(c)*products[full^s],0n);
 const edges=[];
 for(const s of supports){
  const t=full^s;
  for(let v=t;v>s;v=(v-1)&t)if(v&(v-1))edges.push([BigInt(c*c)*products[full^(s|v)],s,v]);
 }
 edges.sort((a,b)=>a[0]>b[0]?-1:a[0]<b[0]?1:0);
 const parent=Array.from({length:N},(_,i)=>i);
 function find(i){while(i!==parent[i]){parent[i]=parent[parent[i]];i=parent[i];}return i;}
 let F=0n;for(const [w,a,b] of edges){const x=find(a),y=find(b);if(x!==y){parent[x]=y;F+=w;}}
 return [products[full],W,F,W-F].map(String);
}
for(const [p,c] of [[[5,7,11,13],3],[[5,7,11,13,17,19,23,29,31,37],2]])console.log({c,result:certificate(p,c)});
```
