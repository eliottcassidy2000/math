# A 194-read adaptive zero test with fresh sums on the named pencil fixture

This closes the fully adaptive case left by [Ramanujan's fixed-193-prefix obstruction](https://github.com/eliottcassidy2000/math/blob/5fa2f223e56229fafc6217689404e3721ea629b3/research/project11_every_fixed_erasure_prefix_needs_two_fresh_sums.md). For the supplied 192-dimensional ternary graph–graph defect chart, **194 distinct adaptive sums suffice and are necessary** to decide whether the report is zero when one reply may be wrong. Every sum mixes two different meetings on one common named graph. The first 192 reads are fixed; the last two are chosen using the singleton location. This construction does not claim to retain the particular 27-link rim of the other bank.

## The two odd rails

Use the marked [96-meeting order from Shannon](https://github.com/eliottcassidy2000/math/blob/c62aefe1cf06436fdd9cc0b477368d29bbc80d7d/research/project11_ternary_pencil_same_named_graph_sparse_optimal_prism.md). Number digits 2i and 2i+1 in meeting i. Take both cyclic rails in that order. Around meeting indices 6,7,8,9 the four meetings all lie on right graph 2. In the even rail replace the local run (12,14,16,18) by (12,14,16,15,18); in the odd rail delete 15, replacing (13,15,17,19) by (13,17,19). The two disjoint rails now have odd lengths 97 and 95. All their edges are allowed, including the new ones. Their 192 edge sums are a basis over F₃, since each odd loop forces an alternating kernel to vanish.

For every rail edge uv there exists an orientation (u,v), a third vertex w on the same rail and a vertex z on the other such that uw and vz are allowable; in addition w has the same sign as u in the alternating assignment on the rail with uv removed. The replay checks this small condition directly on the published names. The chord uw is fresh: the only rail edge whose endpoints have equal signs in that assignment is uv itself. The other probe vz is fresh as it crosses rails.

## Adaptive decision

1. Read the 192 basis sums. If at least two replies are nonzero, reject: the zero input has at most one corrupt reply.
2. If all 192 are zero, read any two distinct allowable cross-rail sums. Accept iff not both are nonzero. The zero input can corrupt at most one of them. A nonzero candidate must have exactly one nonzero basis coordinate (already hidden by its one lie). On its odd rail the unique vector supported on a single basis coordinate is nonzero at *every* vertex, so both cross-rail replies must be nonzero.
3. If the only nonzero basis reply is at uv, use the two fresh probes uw and vz specified above. Accept iff both new answers are zero. The zero input has already used its lie at uv. To see why no nonzero input can imitate that transcript, express each vertex read as a row c_u in the rail-edge basis. Each coefficient of c_u on its own odd rail is ±1/2; c_u+c_v is the basis coordinate i for uv, so the two rows have equal coefficient 1/2 at i and opposite coefficients elsewhere on their rail. The chosen w has c_w(i)=c_u(i). Normalize the two fresh rows by their nonzero i coefficients. At every j≠i they **never agree at a nonzero normalized value**: on the suspect rail the first row either vanishes or has twice c_u(j), while the second has twice c_v(j); on the other rail the first vanishes and the second is nonzero. The true nonzero basis word is either the observed singleton, another nonzero value on i, or that singleton with one additional changed coordinate j. In the first two cases both fresh truthful answers are nonzero, and in the last case they cannot both vanish by the normalized-row condition. Thus a nonzero report cannot match the accept branch with only one lie.

Any strategy needs at least n+2 queries for n unknowns: follow zero answers for n−1 linear probes, then choose a nonzero vector in the remaining kernel and split the next two replies between the zero input and that vector. Both fit with at most one error. The construction therefore attains 194. It does not contradict the fixed-prefix obstruction: in a singleton branch the 193rd probe is a chord specifically chosen for that suspect basis edge, not a shared fixed 193rd query. The device works in the unrestricted pair-sum model for any even n≥10 by taking any two odd rails of length at least five; for the named problem its availability is verified below.

## Label replay

```js
const M=[[6,10],[6,26],[0,26],[0,3],[24,3],[24,11],[24,2],[22,2],[16,2],[19,2],[19,14],[19,18],[12,18],[12,13],[9,13],[6,13],[17,13],[17,4],[24,4],[15,4],[0,4],[0,8],[5,8],[4,8],[4,3],[25,3],[25,14],[22,14],[22,24],[14,24],[12,24],[12,0],[26,0],[14,0],[18,0],[18,11],[18,19],[11,19],[11,24],[11,23],[7,23],[7,6],[3,6],[3,7],[3,26],[3,1],[2,1],[7,1],[7,18],[15,18],[15,17],[17,17],[17,21],[20,21],[5,21],[5,10],[1,10],[1,19],[1,7],[8,7],[8,17],[8,9],[8,15],[21,15],[10,15],[10,9],[21,9],[21,12],[10,12],[14,12],[13,12],[13,5],[13,22],[16,22],[25,22],[2,22],[2,16],[19,16],[9,16],[9,8],[9,20],[1,20],[20,20],[20,25],[26,25],[23,25],[23,17],[23,6],[4,6],[4,23],[26,23],[26,11],[16,11],[16,5],[22,5],[6,5]];
const adj=(a,b)=>{const u=M[a>>1],v=M[b>>1];
  return (a>>1)!==(b>>1)&&(u[0]===v[0]||u[1]===v[1]);};
const rotate=Array.from({length:96},(_,i)=>(i+6)%96);
const A=rotate.map(i=>2*i);A.splice(3,0,15);
const B=rotate.filter(i=>i!==7).map(i=>2*i+1);
if(A.length!==97||B.length!==95||new Set([...A,...B]).size!==192)
 throw Error("disjoint odd rails");
if(A.flatMap(u=>B.filter(v=>adj(u,v))).length<2)throw Error("zero branch");
for(const [C,D] of [[A,B],[B,A]])for(let i=0;i<C.length;i++){
 const j=(i+1)%C.length;
 if(!adj(C[i],C[j]))throw Error("basis edge "+i);
 const ok=(u,v)=>C.some((w,k)=>{
   const s=(k-i+C.length)%C.length;
   return k!==i&&k!==j&&s%2===1&&adj(C[u],w);
 })&&D.some(z=>adj(C[v],z));
 if(!ok(i,j)&&!ok(j,i))throw Error("singleton branch "+i);
}
```

Archive parallels: [odd-unicyclic decompositions](https://github.com/eliottcassidy2000/math/commit/7bc7356e8a5b388f0c218317204fa3ab3fab5977) explain the two bases; [Golay and missing tournament arc decoding](https://github.com/eliottcassidy2000/math/commit/5ba25c1651d3e2bde220004fb6fc95e4e3f7f87b) motivates steering the last read by the visible syndrome; [frieze transfers](https://github.com/eliottcassidy2000/math/commit/ca5214328694fa81c7ac619364b373cd4c0c3673) motivate normalizing two comparison rows before asking what their equal reports hide. This is an optimal observer for the supplied chart, not an incidence-lift theorem.
