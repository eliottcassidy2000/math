# A common Frobenius must split bijective charts or contract their overlap

[Hadamard's signed compiler](https://github.com/eliottcassidy2000/math/blob/8e879402817bc72987ad608af580a9c34adc28fc/research/one_seam_sharp_signed_height_and_frobenius_gluing_gate_20261214.md) reaches the optimal marked height, but the two sign charts do not carry a common Frobenius preserving both evaluations. [Euler's evaluation rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/4a3edae3c057f15664086f9698f67e349ac35e95/cards/marked-ray-escape/frobenius-ramified-sign-rigidity.md) shows why more agreeing digits will not fix that problem. Here is an order-theoretic saturation proof and an exact rule for the alternative in which evaluation charts can collapse.

## 1. Conductor saturation with a bijective action

Let A=W(k), k a finite field of characteristic p, B=A^r, and R⊂B an A-order: a subalgebra containing diagonal A with p^c B⊂R for some finite c. Suppose a Frobenius lift on R extends to an automorphism Φ of B. Then R=B.

Take the smallest such c. If c≥1, for every b∈B, x=p^c b belongs to R and x^p∈pR, since pc≥c+1. The Frobenius condition Φ(x)≡x^p mod pR gives p^cΦ(b)∈pR. Cancel p in B and use surjectivity of Φ to get p^(c−1)B⊂R, a contradiction. Once R=B, a Frobenius lift must fix each primitive idempotent: in the residue product, Frobenius fixes them and a genuine permutation would already act differently modulo p. Thus even a tower that *permutes* its integral evaluation charts bijectively cannot repair a congruence gluing. This is a small local saturated-order test in the setting of [Borger–de Smit's integral Frobenius actions](https://arxiv.org/abs/1105.4662), not a claim about every finite étale generic algebra.

For the two sign evaluations, the original order is {(a,b):a≡b mod 2}. The repair that keeps both evaluations separately is the full product, adjoining the idempotent with coordinates (1,0), formally (1+t)/2. It is integral as an element of the product, but it is not in the original order. Acting by t↦1 instead is a different repair: it sacrifices the negative evaluation.

## 2. Exact contraction criterion for congruence charts

Specify symmetric overlaps n_ij≥0, with n_ii=∞, finite off the diagonal, and n_ij≥min(n_ik,n_kj). Set R_n={x∈A^r:x_i≡x_j mod p^(n_ij) for all i,j}. Let σ be the unramified Frobenius of A. A map of indices f gives the chart operator Φ_f(x)_i=σ(x_(f(i))). This is a common Frobenius lift on R_n **iff**

    n_(i,f(i))≥1 for every i;
    n_(f(i),f(j)) ≥ n_ij+1 whenever i≠j and n_ij≥1.

A prescribed n_ij is the exact minimum valuation of x_i−x_j on R_n: assign p^(n_ij) to the equivalence class of i at level n_ij+1, and zero elsewhere. Thus the first condition is precisely componentwise reduction to Frobenius. Given that, membership of Φ_f(x)−x^p in pR_n means its pairwise differences are divisible by p^(n_ij+1). If n_ij≥1 then x_i^p−x_j^p already has that divisibility by the binomial theorem. As σ preserves valuations, the remaining requirement on Φ_f is exactly the second condition. If n_ij=0 nothing beyond coordinatewise divisibility by p remains. These conditions also imply Φ_f(R_n)⊂R_n, since Φ_f(x) differs from x^p by an element of pR_n.

So each modulo-p component is preserved by f and its overlaps deepen by at least one each time. Inside a nonsingleton component all indices eventually reach the same fixed index: after more iterations than the largest finite overlap, all their images agree, and the resulting constant map commutes with f. Distinct modulo-p components are never identified. In the two-chart sign order, the only preserving-ring lifts therefore choose one evaluation for both outputs. In a genuinely nested example n_01=2, n_02=n_12=1, the map (0,0,1) is legal and collapses the component in two iterates, but swapping the two deeper charts is not legal. This separates descent by forgetting charts from an invertible marked symmetry.

The executable check below tests all 27 index maps on this three-chart example modulo 27. Reduction through p³ suffices because the most stringent overlap is n=2 and evaluating Φ_f(x)−x^p in pR tests one further digit. The test is finite, while the two statements above are general. The connection to [two-bank equivariant choice](https://github.com/eliottcassidy2000/math/blob/71b32b5e4fae96cc431c6ec61c697ab6a3bf08d6/research/frobenius_equivariant_marked_bank_obstruction_and_exact_palettes_20261214.md) and the [space/difference coordinate comparison](https://github.com/eliottcassidy2000/math/blob/2d340599d0b52224b99f2f2fe0b5d9958f954574/research/weil_rule90_order_cocycle_and_chanpak_dyadic_density_20261214.md) is that an equivariant labeling or parity quotient does not automatically give the integral carry relation across merged charts. This is not an absolute shtuka or a result on actual prime wall heights.

```js
const ns=[[100,2,1],[2,100,1],[1,1,100]], M=27,p=3;
const V=[];
for(let a=0;a<M;a++)for(let b=0;b<M;b++)for(let c=0;c<M;c++){
 const x=[a,b,c];if((a-b)%9===0&&(a-c)%3===0&&(b-c)%3===0)V.push(x);
}
const ok=[];
for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++){
 const f=[i,j,k];
 const rule=f.every((a,u)=>ns[u][a]>=1)&&f.every((a,u)=>f.every((b,v)=>u===v||ns[u][v]===0||ns[a][b]>=ns[u][v]+1));
 const brute=V.every(x=>{
  const d=f.map((a,u)=>x[a]-x[u]**p);
  return d.every(a=>a%p===0)&&(d[0]-d[1])%27===0&&(d[0]-d[2])%9===0&&(d[1]-d[2])%9===0;
 });
 if(rule!==brute)throw Error(f);if(rule)ok.push(f.join(""));
}

if(V.length!==729||String(ok)!=="000,001,110,111,222")throw Error("replay");
```
