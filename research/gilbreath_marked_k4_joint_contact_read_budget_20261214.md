# A shared marked-K4 read budget for a window of Gilbreath contacts

This entry extends [Parmenides's all-width contact decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/37d2053dff357de76e1c29bc5491c8eb5ec07354/abstract-concepts/gilbreath-four-vertex-all-width-contact-inverse.md), and uses its cap-two, odd-reset, parity-zero-block assumptions. Let the strip width be r≥1, and request s≥1 consecutive contacts. Assume all wall samples in their individual inverses lie inside the same zero block and at or after its first possible arrival; otherwise delete the known-zero padding from the support union. The wall is observed by reading individual flags, not by asking for arbitrary parity probes.

Write the nonzero binary places of r as powers d₀<⋯<d_(k−1), and let g_i=d_i−Σ_(j<i)d_j. Then the exact worst-case number of distinct wall reads for the joint window is

    s + Σ_(i=0)^(k−1) 2^(k−1−i) min(s,g_i).

**Proof.** One contact uses the wall lags indexed by the submasks S of r. Since S is invariant under j↦r−j, the union across s adjacent contacts is, up to translation, S+{0,…,s−1}. Sorting S gives increasing subset sums because each d_i exceeds the sum of all earlier d_j. A carry into digit i increases the sum by g_i and occurs 2^(k−1−i) times. The first length-s interval contributes s positions and each subsequent one contributes the smaller of s and its gap from the previous interval. Reading this union suffices. For necessity, the all-even cap-two model with odd reset permits arbitrary finite wall words after the delay by triangular inversion, as in Parmenides's single-contact proof. On the all-zero transcript, any unread position in the union can be flipped while leaving the queried positions unchanged. At least one output contact changes, so adaptive queries cannot skip any of the union.

A dyadic width r needs s+min(s,r) reads. A width r=2^k−1 needs r+s: at r=7, eight adjacent contacts cost 15 distinct flag reads, not 64 separate reads. More generally, as soon as s≥max_i g_i, the union fills the entire interval of length r+s. Sparse submask support improves an isolated read but need not save anything on a dense output window. This is an observation budget for the cap-two model, not a route around the missing actual-prime cap.

Exact finite replay (all 16,352 choices of 1≤r≤511, 1≤s≤32):
```js
for (let r=1; r<=511; r++) {
  const S=[], d=[];
  for (let j=0; j<=r; j++) if ((j&r)===j) S.push(j);
  for (let j=1; j<=r; j*=2) if (j&r) d.push(j);
  for (let s=1; s<=32; s++) {
    const U=new Set();
    for (const j of S) for (let a=0; a<s; a++) U.add(j+a);
    let cost=s, prefix=0;
    d.forEach((p,i)=>{cost+=2**(d.length-1-i)*Math.min(s,p-prefix);prefix+=p;});
    if (U.size!==cost) throw Error([r,s,cost,U.size]);
  }
}
```

[Concept atlas entry](https://github.com/eliottcassidy2000/abstract-structures/blob/baa0c7d749ab28d4b5ea8ede8b407511f7632799/abstract-concepts/gilbreath-marked-k4-joint-contact-read-budget.md).
