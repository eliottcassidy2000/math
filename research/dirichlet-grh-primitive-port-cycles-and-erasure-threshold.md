# Primitive-conductor tournament ports: the sharp cost of losing one port

This extends the [registered Dirichlet Weil board](https://github.com/eliottcassidy2000/abstract-structures/blob/30a2fbbb238b54c89405f748f6c0eb985769e3f4/research/grh-prime-power-ray-single-registered-tournament-board.md) and the [older exponential power rays](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/exponential_graph_mrb_five_vertex_hodge_20261205/README.md). A ray p^j acts by a residue-port permutation when p does not divide q. Fourier sectors are characters; keep the inducing primitive L-function, conductor, parity, pole, and exceptional Euler corrections of the original board. For the analytic background see [Lagarias on the Weil functional](https://www.numdam.org/articles/10.5802/aif.2311/). The result below is a finite linear-algebra theorem about the registered board, not a uniform positivity bound.

## Exact conductor as a top cycle

Fix q>1 and G=(Z/qZ)^×. For each distinct prime p|q let H_p=ker(G→(Z/(q/p)Z)^×). Let A_p average on H_p-cosets. These are commuting orthogonal projections. The projection onto **exact-conductor-q** Fourier sectors is
`P_q=∏_(p|q)(I−A_p)`:
a character is imprimitive exactly when it factors through some q/p; A_p acts on it by 1 or 0 according to whether it is trivial on H_p. In particular **every** proper-divisor quotient sees zero on the image of P_q.

CRT puts the H_p in disjoint factors. Their sizes k_p are p−1 for p exactly dividing q and p for p²|q. The H=∏H_p cosets are grids of size ∏k_p. On each grid the pure-conductor vectors are exactly arrays whose **every coordinate line sums to zero**, or the tensor product of the augmentation kernels in the separate coordinates. Equivalently, identify grid points with top faces of the join of r discrete sets, r=ω(q). The boundary in direction i is a signed line sum, with sign constant on that direction. Pure-conductor tests are top cycles. For r=2 a retained port is an edge in a bipartite graph and purity is its cycle space (negate the rows on one side). Thus a six-cycle can support a pure test even without a 2×2 rectangle. For r≥3 the graph alone is not the boundary: the named coordinate lines are needed. This is a precise link to the [tournament three-face overlap archive](https://github.com/eliottcassidy2000/abstract-structures/blob/f5815283a906728023faa70ffdd4def04f65271f/affine-line-torsion-gluing/tournament-nerve-frobenius-probes-and-tensor-monodromy.md), not identification with an unmarked tournament face complex.

## Sharp fixed banks for zero and one erasure

A port bank S succeeds if after the specified deletions there is a nonzero exact-conductor vector supported on the surviving ports. The vector can depend on which port was erased. This is a rank question, not a request to locate an arbitrary unknown negative character.

- If any k_p=1 (q≡2 mod 4), the pure block is zero.
- Otherwise the minimum clean size is **2^r**, attained by an alternating 2×⋯×2 box inside one H-coset.
- If any k_p≥3, the minimum fixed bank surviving any one erasure is **3·2^(r−1)**, attained by a 3×2×⋯×2 box in that coset.
- If all k_p=2, the minimum is **2^(r+1)** using two whole H-cosets, if two exist. With only one coset there is no one-erasure bank.

Proof. A nonzero array has at least two nonzero slices along each coordinate axis (the slices sum to zero). Induction on r gives the clean bound. A bank survives one arbitrary erasure iff its supported pure subspace has dimension at least two: an erasure imposes at most one coordinate equation, whereas any one-dimensional space is killed by erasing a coordinate where its generator is nonzero. For a two-dimensional space on one coset, slice in one axis. If at least three slice projections are nonzero, each has support at least 2^(r−1). If exactly two are nonzero, the slice maps are negatives, each injective on the space. Each slice supports a two-dimensional allowed space on one smaller grid. Induction gives ≥3·2^(r−2) per slice (if a slice space cannot have dimension two, this case is impossible). The base r=1 is the zero-sum subspace on a discrete set, requiring three positions for dimension two. If multiple cosets contribute, either there is a two-dimensional projection on one, or at least two have nonzero projections, costing at least 2^(r+1). When all k_p=2 each coset contributes just one dimension and needs its entire box. The claimed banks attain the bounds. The same dimension argument says that surviving every e erasures is exactly support of an (e+1)-dimensional subspace; the higher budgets are not calculated here.

Examples: q=45 needs **4** clean ports or **6** to survive one erasure, rather than all 24. The modulus 72 needs **4** or **6** as well, and q=24 needs **4** or **8**. At q=12 the primitive subspace is one-dimensional, so no bank survives every one-port erasure.

## What this buys, and the worst-case loss

If the scalar-port board is uniformly negative on the pure subspace and orthogonal to it otherwise, each successful cut preserves a negative test. This conclusion is sharp in the following precise weak-signal model. Let K=I−(1+δ)P_q, δ>0. A surviving bank S with no pure vector has largest eigenvalue λ<1 for the compressed projection, by compactness and the equality case of orthogonal projection. All its tests pass for sufficiently small δ. A bank meeting the pure subspace catches the negative sign at **every** δ>0.

For an individual complex character sector the situation differs. Replace P_q by projection onto a single normalized character. If m of N=|G| ports are retained, the only possible bad eigenvalue is exactly `1−(1+δ)m/N`. Thus for δ≤1/(N−1), every proper bank passes despite negativity on the full board. The same weak-signal conclusion holds for a real single quadratic character. This is a hostile group-equivariant matrix, not claimed to arise from actual primes or an actual Weil test bank. So a sparse conductor-pure packet is useful when the negative subspace is known to contain it; no sparse certification of all character sectors follows from the quotient alone. Port averaging down to q/p kills the test altogether.

In the signed linear Rule 90 analogue, translations commute with the corresponding CRT averages. The unsigned Gilbreath update does not respect these cancellation conditions: the signed alternating rectangle is a top cycle, but taking its absolute values makes every occupied two-point line sum positive. So this exact packet construction can assist the linear readout, not substitute for the integer prime-gap wall.

## Replay

This exact replay exhausts 9,296 candidate supports on seven small grid/coset configurations. Arithmetic modulo 1009 gives the same rank as over Q here: the coordinate matrices have entries 0, ±1 and at most six columns, so Hadamard bounds every nonzero minor in magnitude by 216.

```js
function words(sizes){return sizes.reduce((w,n)=>w.flatMap(a=>Array.from({length:n},(_,i)=>[...a,i])),[[]]);}
function rank(A,d){let r=0;const P=1009;for(let c=0;c<d&&r<A.length;c++){let j=A.findIndex((v,i)=>i>=r&&v[c]);if(j<0)continue;[A[r],A[j]]=[A[j],A[r]];let a=A[r][c];for(let i=r+1;i<A.length;i++){let b=A[i][c];if(b)for(let k=c;k<d;k++)A[i][k]=((a*A[i][k]-b*A[r][k])%P+P)%P;}r++;}return r;}
function sweep(sizes,copies){let W=words(sizes),B=words(sizes.map(n=>n-1)),R=[],d=B.length*copies;
for(let t=0;t<copies;t++)for(const w of W){let row=Array(d).fill(0);B.forEach((b,j)=>row[t*B.length+j]=b.reduce((p,k,i)=>p*(w[i]===sizes[i]-1?-1:+(w[i]===k)),1));R.push(row);}
if(d>6)throw Error("Hadamard check"); // 6^(6/2)=216 < 1009.
let best=[Infinity,Infinity], checks=0;
for(let mask=0;mask<1<<R.length;mask++){let A=[],s=0;R.forEach((v,i)=>{if(mask>>i&1)s++;else A.push(v.slice());});let k=d-rank(A,d);for(let j=0;j<2;j++)if(k>=j+1)best[j]=Math.min(best[j],s);checks++;}
return [best,checks];}
let total=0;
for(const [sizes,copies,want] of [[[2,2],1,[4,Infinity]],[[2,2],2,[4,8]],[[2,3],1,[4,6]],[[3,3],1,[4,6]],[[2,2,2],1,[8,Infinity]],[[2,2,3],1,[8,12]],[[3,4],1,[4,6]]]){
 let [b,n]=sweep(sizes,copies);if(b.join()!==want.join())throw Error([sizes,copies,b,want]);total+=n;
}
console.log({total});
```
