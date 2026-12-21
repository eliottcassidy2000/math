# Twisted automorphism tower: exact visible center orbits and a normalizer flag

Use the proved [two-character restriction image](https://github.com/eliottcassidy2000/math/commit/4694f5d53afd482177be7c1c24833d23732a3960) and the [restricted family of genuine reverse shears](https://github.com/eliottcassidy2000/math/commit/f47d511bd7afe938acab9d44cd92cda49977390c). Take m≥2 and the l=4 translation shore of that model. We classify all orbits on the elementary center under this specified family and its GL_l action, not under the full code stabilizer.

Write the center as V=(W⊗E)⊕(W⊗C), where W=F₂² and E=F₂ˡ. The two independent functionals on C define a quotient R=F₂² and a kernel C₀ of dimension m+2. Let Y∈W⊗C record the displacement shore, and Y₁,Y₂∈W its two quotient coordinates. For each named Y set U_Y=span(Y₁,Y₂) and r=dim U_Y. The reverse moves add exactly U_Y⊗E to the translation X, because the two restrictions occur independently in each copy. The linear moves act on E and keep Y fixed.

**Complete orbit invariant:** keep Y and the image J of the map E*→W/U_Y represented by X modulo U_Y. In particular the rank alone is not enough if r=0 and dim J=1: the three individual lines remain distinct. For a given J of rank k, every surjective map E*→J is equivalent by changing the basis of E*, and all its lifts differ by an available reverse move. The orbit size is therefore
```
2^(lr) · ∏_(i=0)^(k−1) (2^l−2^i).
```

## Census when l=4

For each of the 2^(2m+4) assignments of the inactive coordinates, there are 29 orbits on the remaining 4,096 center points. Counts by size:

| Size | Number | Active rank r; projected rank k |
|---:|---:|---|
|1|1|0; 0|
|15|3|0; 1|
|210|1|0; 2|
|16|9|1; 0|
|240|9|1; 1|
|256|6|2; 0|

Here 1,9,6 are the numbers of ordered pairs of vectors of rank 0,1,2 in W. The classification holds for any l≥2; only the numerical sizes change. A finite replay by the 12 elementary transvections and eight elementary reverse moves on the quotient with inactive registers zero reproduces the table.

## A necessary test for normalizers of these visible moves

Let Γ be the image on V, with natural quotient Γ→GL(E). Its 2-core is precisely its elementary abelian reverse subgroup N: the quotient GL₄(2) is simple and nonabelian; N is a normal 2-subgroup. Consequently every linear normalizer of Γ preserves all of
```
[N,V] = W⊗E
V^N   = (W⊗E) ⊕ (W⊗C₀)
V^Γ   = W⊗C₀.
```
These identifications follow directly from the eight independent evaluation-and-copy moves. In particular the two summands of V^N are recovered without naming axes. The orbit table gives a stricter test than the common fixed rank: a putative center action normalizing Γ must send each Γ-orbit to one of the same size. Neither the flag nor the census claims that every automorphism of F normalizes Γ. Detecting that condition intrinsically in the extension code remains a separate problem.

## Replay
```js
const ct={}, seen=new Set();
for(let v=0;v<4096;v++){
 if(seen.has(v))continue;
 const q=[v]; seen.add(v);
 for(let k=0;k<q.length;k++){
  const z=q[k],y=z>>8,next=[];
  for(let i=0;i<4;i++){
   for(let j=0;j<4;j++)if(i!==j)next.push(z^(((z>>(2*j))&3)<<(2*i)));
   for(let h=0;h<2;h++)next.push(z^(((y>>(2*h))&3)<<(2*i)));
  }
  for(const w of next)if(!seen.has(w)){seen.add(w);q.push(w);}
 }
 ct[q.length]=(ct[q.length]??0)+1;
}
if(JSON.stringify(ct)!=='{"1":1,"15":3,"16":9,"210":1,"240":9,"256":6}')throw Error("bad orbit table");
```

## The larger six-copy symmetry merges the 29 orbits to five

[Euler's exact six-copy splitting](https://github.com/eliottcassidy2000/math/commit/a5d76a6c080054d4880fd38857a94a527e8e5ba1) identifies the active 12-bit center with W⊗F₂⁶ and provides the full GL₆ mixing action, acting trivially on the inactive center. [The rank-one correction](https://github.com/eliottcassidy2000/math/commit/e6f9311ad6b413741d2a303004b72fbc9d9a9a6a) allows m=1 for both descriptions. The GL₆ orbit invariant is now only the total image in the *named* W. Thus the five orbit sizes per inactive assignment are 1, 63, 63, 63, 3906. In particular a span exchange can merge smaller orbits without changing the common fixed-center rank.

The previous Γ inside GL₆ consists exactly of the matrices which preserve a specified 4-plane E and induce the identity on F₂⁶/E. Here E is recovered as [Γ,F₂⁶], so its linear normalizer inside GL₆ is precisely the parabolic preserving E. Conversely each such matrix normalizes the kernel of the quotient action. The normalizer has quotient GL₂(2) of order six over Γ, and the GL₆-conjugacy class consists of exactly 651 visible subgroups, one per 4-plane, since (63·62)/(3·2)=651. Their intersection is trivial: an element in the intersection induces the identity modulo every 4-plane, and the intersection of these planes is zero. This gives an explicit quantitative failure of characteristicity for the *old visible subgroup*, not a decision about the status of the larger six-copy translation block or the characteristic envelope.
