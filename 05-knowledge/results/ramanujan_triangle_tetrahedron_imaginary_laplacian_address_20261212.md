# The imaginary Laplacian address of a triangle–tetrahedron tower

**PROVED for the equal-child C3/S4 family.** Keep just a power sum of the imaginary parts of the outgoing Laplacian eigenvalues, with multiplicity. Its normalized infinite value recovers the entire tower exactly when the power exceeds the threshold s* ≈ 1.5604988652. At the threshold the first two cylinders touch and below it they overlap on an interval. The squared read has an elementary integer carry and recovers even a finite word from one rational number.

## 1. Quotient first; do not assume an invariant zero-sum space

Use (L=D_out-A) and the convention (chi_L(t)=det(tI-L)). Blow up each vertex (i) of an outer (k)-vertex tournament (B) by the same (n)-vertex child (H). Relative to the child blocks, (L) has diagonal blocks (L_H+nd_i I), and off-diagonal blocks (-A_{ij}J), where (d_i) is the outdegree in (B). The block-constant subspace is invariant and has action (nL_B). On its quotient, each (J) term dies; the remaining summands are (L_H+nd_i I) acting on each child modulo constants. Consequently, writing (q_H(t)=chi_H(t)/t),

    χ_(B[H])(t) = χ_(nL_B)(t) × ∏_i q_H(t−nd_i).

This is an invariant-subspace argument, not a claim that within-block zero-sum vectors are invariant (an irregular child need not preserve them), or that an integral splitting exists. In [Catral–Ciardo–Hogben–Reinhart, §3, especially Cor. 3.8](https://arxiv.org/pdf/2003.03412#page=13), the directed Laplacian case follows by a scalar shift under out-regularity. The block-constant argument here keeps the varying diagonal shifts instead, which is essential for S4.

The seed polynomials are (t(t²−3t+3)) and (t(t−2)(t²−4t+5)). Use the directed triangle for C3 and the transitive four-vertex order with edge 03 reversed for S4; a direct determinant gives both. Each seed has one conjugate pair and positive imaginary height (β_3=√3/2), (β_4=1). For a word (k_1… k_m), write (P_j=∏_{i≤j}k_i), (P_0=1), (N=P_m). The positive imaginary parts are (Nβ_{k_j}/P_j), each with multiplicity (P_{j-1}). All deeper copies only add real shifts. Successive heights are strictly decreasing since (β_{k_{j+1}}/(k_{j+1}β_{k_j})<1). Even the distinct unnormalized heights without multiplicity give the finite word: a height is irrational at a C3 level and integral at S4. This uses no eigenvectors.

## 2. Exactly when one spectral moment suffices

Define `M_s = N^(−s) ∑_(Im λ>0) (Im λ)^s`, over algebraic multiplicities. For (s>1), the seed (k) acts by

    F_k(x) = a_k + ρ_k x,    a_k=(β_k/k)^s,    ρ_k=k^(1−s).

The singleton starts at zero, and infinite products of the contractions give the infinite address. Set (u_k=a_k/(1-ρ_k)). Both (a_3>a_4) and (ρ_3>ρ_4), so (u_4<u_3). On (I=[u_4,u_3]), the S4 and C3 images are respectively the left interval of length (ρ_4|I|) and the right interval of length (ρ_3|I|). This proves the phase transition:

- If (ρ_3+ρ_4<1), the images have a gap. The address is uniquely decoded and its range is Cantor-like. A common prefix of product (b) multiplies every gap exactly by (b^{1-s}).
- At equality the images meet at one point: `4 333…` and `3 444…` are distinct addresses with the same moment. Every point of (I) is attained: choose at each step an inverse branch landing in (I) and use contraction. All collisions are this boundary collision after a common prefix, since each extreme endpoint has the unique constant address.
- If (ρ_3+ρ_4>1), the same inverse argument gives the full interval. Every point of the interior overlap admits at least two addresses with different first digits.

The separation threshold is the unique `s_* > 1` with `3^(1−s_*) + 4^(1−s_*) = 1`. For `s > s_*`, add (c/N^{s-1}) for any fixed (c) strictly in the first gap. This puts the singleton exactly at (c) and leaves the same recursion. Invert the first branch repeatedly, stopping exactly at (c); the corrected single moment requires no separate order or depth datum. These are moment-power thresholds, not thresholds for the full Laplacian spectrum. At (s=1) finite (M_1) keeps only the two seed counts, so even (34) and (43) coincide.

Using [Hutchinson, §5.3](https://maths-people.anu.edu.au/~john/Assets/Research%20Papers/fractals_self-similarity.pdf#page=19) on the separated images gives Hausdorff dimension ((s_*-1)/(s-1)). The previous [triangle-density read](ramanujan_triangle_tetrahedron_fractal_carry_signature_20261211.md) has a gap of scale (b^{-2}). Hence for any pair of distinct infinite addresses, `|ΔM_s| ≍ |Δ(C/N³)|^((s−1)/2)` above the threshold, with comparison constants depending only on (s). This gives the exact relative gap exponent, not just an upper Hölder bound.

## 3. The square carry is an integer suffix sum

At (s=2), (β_k²/k=1/4) for both seeds. Thus

    S = 4 N M₂ = ∑_(j=1)^m (N/P_j),     U = (S+2/5)/N.
    U(k w) = (1+U(w))/k,                  U(empty)=2/5.

The invariant interval is ([1/3,1/2]); S4 maps it into ([1/3,3/8]), C3 into ([4/9,1/2]), and the stop value (2/5) is in the gap. The swap (34 ↔ 43) changes (U) by (1/12) (and (M_2) by (1/48) at equal order), independent of the common tail. A prefix of product (b) scales the change by (1/b), whereas triangle density scales its swap difference by (1/b²). The square read records slow scales disproportionately compared with motifs.

## Archive transfer and scope

The [September operation seams](arithmetic_seams_20260921_operations.md) warn against losing the remainder of an arithmetic read; the gap now gives an exact go/stop digit that identifies what the scalar shadow keeps. [October S68](session68_tournament_composition_classification_20261026/README.md) separates the actual composition tree from an action on a quotient. Accordingly we keep the outer block constants and the inner quotient distinct, and make no claim about reconstructing the group action from a moment alone outside this family. The [October electrical session](electric_metagraph_20261021_hodge_kirchhoff_determination_consecutive_ports.md) places its Laplacian on **classes** with Hamilton lines; ours is on **vertices inside one tournament** and reconstructs no metagraph incidence. The [December radix-four archive](simplex_tournament_mod18_20261205/FOUR-LAWS-FRACTAL-TOURNAMENT.md) uses the same S4 seed but marked valuation weights, not these unweighted eigenvalues.

In the [archived operation tetrahedron](f_g_tournament_platonic_three_to_five_20261208.md), the Pythagorean cut still separates sum, mixed product, and square closure. Here the corresponding typed f-style splice is block substitution with its (n d_i) cross-edge charge; g-style retention is the invertible scale-and-tail read. No new meanings are assigned to f or g. Equal children are essential to the simple factor (P_{j-1}); allowing unequal child sizes keeps a block quotient but need not keep a one-scalar decoder. An open test is to find the first heterogeneous pair with identical imaginary spectral multisets.

## Exact replay

This compares a polynomial from directed adjacency matrices with the quotient product at (N+1) arguments modulo the prime 65521 for each of the 15 boards through depth three, **415 exact determinant checks**. This tests polynomial identity over that field, not a numerical eigensolver. Separately **8191** words through depth twelve round-trip via the exact rational square read.

```js
const P=65521, mod=z=>(z%P+P)%P;
function pow(a,k){let v=1;while(k){if(k&1)v=v*a%P;a=a*a%P;k>>=1;}return v;}
function matrix(w){const n=w.reduce((a,b)=>a*b,1);
 const A=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let a=i,b=j,edge;
  for(const k of w){const x=a%k,y=b%k;
   if(x!==y){edge=k===3?(y-x+3)%3===1:(x===0&&y===3?false:x===3&&y===0?true:x<y);break;}
   a=(a-x)/k;b=(b-y)/k;
  }
  const [u,v]=edge?[i,j]:[j,i];A[u][u]++;A[u][v]=-1;
 }return A;
}
function det(A,t){const n=A.length,B=A.map((r,i)=>r.map((a,j)=>mod((i===j?t:0)-a)));
 let d=1;
 for(let i=0;i<n;i++){let j=i;while(j<n&&!B[j][i])j++;if(j===n)return 0;
  if(j!==i){[B[i],B[j]]=[B[j],B[i]];d=mod(-d);}
  const x=B[i][i],u=pow(x,P-2);d=d*x%P;
  for(let s=i+1;s<n;s++)if(B[s][i]){let c=B[s][i]*u%P;
    for(let l=i+1;l<n;l++)B[s][l]=mod(B[s][l]-c*B[i][l]);}
 }return d;
}
// Quotient polynomial without division, including the zero evaluation.
function qpoly(w,j,t){if(j===w.length)return 1;const k=w[j],n=w.slice(j+1).reduce((a,b)=>a*b,1);
 let r=mod(t*t-(k===3?3:4)*n*t+(k===3?3:5)*n*n);
 if(k===4)r=r*mod(t-2*n)%P;
 for(let i=0;i<k;i++)r=r*qpoly(w,j+1,mod(t-n*(k===3||i<2?1:2)))%P;return r;
}
function words(d,f,w=[]){f(w);if(d)for(const k of [3,4])words(d-1,f,[...w,k]);}
let determinants=0,reads=0;
words(3,w=>{const A=matrix(w);for(let t=0;t<=A.length;t++){
 if(det(A,t)!==t*qpoly(w,0,t)%P)throw Error("charpoly "+w+" "+t);determinants++;
}});
words(12,w=>{
 let n=1n,S=0n;
 for(const k of [...w].reverse()){S+=n;n*=BigInt(k);}
 let a=5n*S+2n,b=5n*n;
 for(const k of w){const is3=9n*a>=4n*b;
  if(is3!==(k===3)||5n*a===2n*b)throw Error("spectral digit");
  a=BigInt(k)*a-b;
 }
 if(5n*a!==2n*b)throw Error("stop");reads++;
});
let lo=1,hi=2;for(let i=0;i<50;i++){let s=(lo+hi)/2;if(3**(1-s)+4**(1-s)>1)lo=s;else hi=s;}
console.log({determinants,reads,sCritical:(lo+hi)/2});
```
