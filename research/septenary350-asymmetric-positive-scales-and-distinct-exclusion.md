# The two 350-row Fano carriers have the same scale semigroup even without symmetry

For either of the [two 350-permutation carriers](https://github.com/eliottcassidy2000/math/blob/e9ceec3e76455d11c23a6b42d7cacaf08b1277a6/research/septenary39-target-specific-cofinite-carriers-350.md), the positive scales with repeats and **no invariance imposed on the bank** are exactly
```
7, 13, 14, 16, 20, 21, and every integer ≥23.
```
Neither carrier admits a positive lift using distinct rows, at **any** scale. This strengthens the [order-21 semigroup result](https://github.com/eliottcassidy2000/math/blob/3c4e69d4b7284fae29dfb506de73359bc813812f/research/septenary350-two-carriers-exact-conductor-and-hilbert-basis.md) for these two named carriers only. It is not a lower bound for all supports and does not settle width 39.

## Integer orbit totals, not orbit averages

Let H be a fixed Singer normalizer of order 21, and let O be one of its orbits on a chosen carrier. The unknowns here are x_O = total multiplicity of the original bank on O, not a requirement that the bank have constant multiplicity there. If A_O is the sum of the original transport columns in O, summing all 21 translates of the bank gives the necessary reduced equality
```
Σ_O (21/|O|) A_O x_O = 21 d D,      x_O∈ℕ.
```
If the bank has no repeats, also x_O≤|O|. The projection retains the stabilizer multiplier **before** demanding integrality. This uses one normalizer, with no conjugate compatibility, so a failure already excludes any asymmetric bank on the carrier.

For each carrier, the numbers of nonnegative integer profiles at scales 1 through 22 (with repeats allowed) are exactly
```
0,0,0,0,0,0,8,0,0,0,0,0,8,15,0,1,0,0,0,15,22,0.
```
Every nonzero scale on that list has a verified positive lift in the cited order-21 construction, which also gives the entire tail from 23. Thus we need not assume that each surviving projected profile comes from an original bank. For distinct rows the capacity bound is 39d≤350, so only scales 1 through 8 need testing. With x_O≤|O| there are no profiles, even though repeated-row scale seven has several.

## Replay

Use the [410-row orbit-total solver](https://github.com/eliottcassidy2000/abstract-structures/blob/04fa0c2a398c92d0622dfd27bac0ef6a3f50b135/abstract-concepts/septenary39-asymmetric-repeated-first-scale-twelve-on-410.md) through its `bound` function, before `const K=`. Add a parameter `distinct=false` to `bound(U,d)` and replace the initializer 1008 in its coordinate `cap` reduction by `distinct?XX[j][0]:1008`; leave the elimination prime 1009 unchanged. Then run:
```js
const common=["2143576","1235476","1254637","1543276","1237654","1257634","1256437","1367452"];
const saved=XX.map(([n,x])=>x.slice());
const wanted="0,0,0,0,0,0,8,0,0,0,0,0,8,15,0,1,0,0,0,15,22,0";
for(const w of ["1347562","1347256"]){
 const K=[...common,w],P=new Set(K.flatMap(k=>GA.map(g=>act([...k].map(Number),g).join(""))));
 const U=B.map((_,i)=>i).filter(i=>P.has(B[i].key));
 if(P.size!==350||U.length!==26)throw Error("carrier");
 for(const j of U)XX[j][1]=saved[j].map(x=>x*(21/XX[j][0]));
 const rows=Array.from({length:22},(_,i)=>bound(U,21*(i+1)).hits.length);
 if(rows.join()!==wanted)throw Error("orbit profile");
 for(let d=1;d<=8;d++)if(bound(U,21*d,true).hits.length)throw Error("distinct row profile");
 for(const j of U)XX[j][1]=saved[j];
}
```
The modular elimination here enumerates all bounded free coordinates. The caps are below 1009, so a pivot residue has at most one legal integer representative. Each surviving profile is checked again against the original integer equations. The exclusions are exact, not a statistical symmetry assumption.
