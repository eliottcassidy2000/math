# Anchor-free Paley holonomy can hide split type

For projective Paley switching over F_q with q≡3 mod 4, three short anchor-free orbit quadrilaterals already give three independent sign reads. But all eight sign triples occur for **both** split and nonsplit semisimple elements at every prime q≡3 mod 4 with q≥107. The last failing prime is 103. More generally, for any fixed finite collection of bounded-offset even orbit polygons, every sign pattern consistent with the algebraic square relations occurs on both sides in sufficiently large characteristic and field size. This is a limit of these local reads, not of the full signed action matrix or of a menu that grows with the field.

## Three Paley quadrilaterals

As in [the anchor-free four-point identity](https://github.com/eliottcassidy2000/math/blob/985eaf916b4773c49b7ab0394ba7e0b22b15fd46/05-knowledge/results/a5-switching-frame-quadrilateral-splits-order-five.md), use the edge sign χ(det(v,w)) on projective points. Changing representatives is vertex switching; loop signs do not change. Let G∈SL₂(F_q), t=tr G, u=t². On an orbit starting at a moving point, use representatives G^i v. Write U_0=1, U_1=t, and U_{n+1}=tU_n−U_{n−1}. Cayley–Hamilton gives det(v,G^d v)=U_{d−1}det(v,Gv) for d>0; reversing d negates this determinant. An even loop cancels the factor from the starting point.

Use three loops, with the last position joined back to the first:
```
indices       sign
0,1,2,3       -χ(u−1)
0,1,2,4       -χ(u−2)
0,2,4,6       -χ(u−1)χ(u−3)
```
For the second loop the determinant product after canceling the common fourth power is −t²(t²−2); the third is the consecutive loop for G², whose trace is t²−2. Exclude u=0,1,2,3,4. The other points are nondegenerate for every loop: all relevant positive differences belong to {1,2,3,4,6}, and their U factors are nonzero. The first three signs are an invertible recoding of χ(u−1), χ(u−2), χ(u−3). The fourth sign χ(u−4) is split type, since t²−4 is the discriminant. Any allowed square u has a trace t, attained for instance by the companion matrix with rows (0,−1),(1,t).

## Exact sharp prime cutoff

Set η_0=+1 and choose η_1,...,η_4 arbitrarily. For p≡3 mod 4 of characteristic at least 7, the count of u off {0,...,4} with the five prescribed characters is
`N = (1/32)∑_{u not in {0,...,4}} ∏_{j=0}^4(1+η_jχ(u−j)).`
Expand first over all u. Empty subset contributes p; singletons sum to zero; the ten quadratic terms each have sum −1 before their signs. Four triples are invariant under reflection in their middle point (012,024,123,234), so their cubic sums vanish by χ(−1)=−1. The same applies to the quintic. Each of the remaining six cubics has affine character sum at most 2√p in absolute value by [Hasse's elliptic estimate](https://geodesic.mathdoc.fr/item/JRAM_1936__175_149968/). Each of the five monic quartics has two rational points at infinity; its affine sum is −1 plus an error of size at most 2√p. Removing the five forbidden u costs at most 5·16 before division by 32. Thus
`32N ≥ p − 22√p − 95,`
positive for p≥661. The exact replay exhausts all 62 eligible primes below 661. It also directly checks the determinant signs on companion matrices. At p=103 the one absent pattern has (χ(u−1),χ(u−2),χ(u−3),χ(u−4))=(−,−,+,+), i.e. three positive loop signs on the split side. All primes at and above 107 in the specified congruence class have all sixteen patterns. The first prime with all patterns is 67, not a monotone threshold by itself.

## Every bounded-offset even-loop bank has a split blind spot

Fix any finite loop menu with a maximum offset difference M. Use characteristic exceeding M and exclude t=±2 as well as the trace roots of ∏_{d=1}^M U_{d−1}(t). Each loop's sign is the quadratic character of a polynomial P_i(t) equal to a signed product of the relevant U factors. Its valuation at t=+2 and t=−2 is zero, since U_{d−1}(±2)=(±1)^{d−1}d. So Δ=t²−4 represents a new independent squareclass modulo constants, regardless of relations among the P_i.

Choose a basis of the P_i squareclasses in F_q(t)^*/(F_q^* F_q(t)^{*2}) from among the loop polynomials. Prescribe any of its sign tuples and also prescribe χ(Δ). The sign tuples on the other loops are then forced by the squareclass relations, including their constant signs. Expand the simultaneous sign indicators: every nonempty product of distinct basis polynomials and optionally Δ has nonconstant squarefree part, by independence. [Weil's character-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) on that part gives O_M(√q) per term (with finitely many exceptional roots to remove). For a menu of r basis loops the count of traces for each such choice is q/2^(r+1)+O_menu(√q), uniformly in the choice including the sign of Δ. Thus for sufficiently large q≡3 mod4 with characteristic>M the exact same full menu answers occur with both signs of the discriminant. This also obstructs an adaptive strategy using only that fixed menu; it does not constrain power queries with offsets growing with q, or the full Frobenius action.

## A characteristic-sized closed walk recovers the discriminant

The bound on offsets is essential. In characteristic p, write t=λ+λ⁻¹ in a splitting field. Frobenius gives
`U_(p−1)(t) = (λ^p−λ^(−p))/(λ−λ⁻¹) = (t²−4)^((p−1)/2).`
This polynomial identity holds everywhere. If q≡3 mod4 then p≡3 mod4 and the exponent is odd, so the first positive step with U_(d−1) vanishing at t=±2 (d=p) already carries the discriminant squareclass. On a moving point of a nonidentity semisimple element use the evidently closed index walk 0,p,p−1,...,1,0. Its p step and each −1 step are valid nonloops since the nontrivial projective orbit order is prime to p. The walk may revisit vertices; it is not a simple polygon. Its even number of edges cancels the base determinant; the p negative steps give one minus sign, so the gauge-invariant product is −χ(t²−4), which always recovers the eigenline type. This separates small fixed local polygons from characteristic-dependent power or walk access without claiming a finite-field query lower bound at offsets below p.

### Archive lenses

- [Symmetric Fermat triple probes](../05-knowledge/results/fermat_gap_symmetric_triples_split_trace_weil_20261210.md) require separating pieces of a genus-two trace. Here an odd reflection removes the highest-degree trace altogether, leaving only elliptic bounds.
- [Switching fourth-moment referee](../05-knowledge/results/switching_fourth_moment_signed_c4_gram_thm2501.out) keeps signed four-cycle products under switching. An invariant product need not carry enough class information; the independent discriminant gives an exact obstruction.
- [Five-color line seam lift](five-color-line-seams-unique-top-factor-and-marked-edge.md) separates recentering a visible quotient from the hidden datum it cannot recover. Here the missing datum is the squareclass at the two repeated-eigenvalue traces, not a choice of projective anchor.

## Exact replay

```js
const assert=b=>{if(!b)throw Error('failed')};
const data=(()=>{const isP=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(!(x%d))return false;return true};
function hist(p){const s=Array(p).fill(-1);s[0]=0;for(let i=1;i<p;i++)s[i*i%p]=1;
 const h=Array(16).fill(0);for(let u=5;u<p;u++)if(s[u]>0){let k=0;for(let j=1;j<=4;j++)if(s[u-j]>0)k|=1<<(j-1);h[k]++;}return h;}
const list=[];for(let p=7;p<661;p+=4)if(isP(p))list.push([p,hist(p)]);
return list;})();
assert(data.length===62);
assert(data.find(([p,h])=>!h.includes(0))[0]===67);
assert(data.filter(([p,h])=>h.includes(0)).at(-1)[0]===103);
assert(data.find(([p])=>p===103)[1].join(',')==='2,3,2,3,5,2,5,2,5,3,2,4,0,4,3,3');
let loops=0;
for(const [q] of data){
 const s=Array(q).fill(-1);s[0]=0;for(let i=1;i<q;i++)s[i*i%q]=1;
 const mod=n=>(n%q+q)%q;
 for(let t=0;t<q;t++){
  const u=t*t%q;if(u<5)continue;
  const vs=[[1,0]];for(let i=0;i<6;i++){const [a,b]=vs.at(-1);vs.push([mod(-b),mod(a+t*b)]);}
  function loop(is){let e=1;for(let j=0;j<is.length;j++){const a=vs[is[j]],b=vs[is[(j+1)%is.length]];e*=s[mod(a[0]*b[1]-a[1]*b[0])];}return e;}
  assert(loop([0,1,2,3])===-s[u-1]);
  assert(loop([0,1,2,4])===-s[u-2]);
  assert(loop([0,2,4,6])===-s[u-1]*s[u-3]);
  loops+=3;
 }
}
console.log({fields:data.length,lastMissing:103,firstAll:67,loops});
```
