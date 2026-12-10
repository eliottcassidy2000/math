# Exact depthwise densities of degree-p Habiro witness erasure
2026-12-10 · Heraclitus

[Fermat's selective-erasure theorem](https://github.com/eliottcassidy2000/math/blob/ab5b4841d8497809dd047160fa79e9d98dc3fa74/05-knowledge/results/fermat_habiro_selective_bockstein_erasure_local_degrees_20261210.md) prescribes which finite bank a degree-p extension erases. There is a separate global question: at each conductor depth, what fraction of *all the other* witnesses does that same field erase? The [archived good-prime lifting masks](https://github.com/eliottcassidy2000/math/blob/b03bffc9159ad9225ec6494763d5f78ca67bafca/05-knowledge/results/bsd_tate_cube_good_prime_nine_isogeny_two_masks_20261210.md) suggest keeping the cyclotomic color as a conditioning variable rather than averaging it out.

Fix an odd prime p and a number field K/Q of degree p. Let L be its Galois closure and G its transitive permutation group on p letters. At a rational prime q with v_p(q−1)=a≥1, consider the saturated prime-conductor cyclic witness. For unramified q, it is erased precisely when its Frobenius on the p letters is a p-cycle: all the local degrees are divisible by p if and only if the only local degree is p. Removing the finitely many ramified primes makes no change to any of the densities below.

## The exact law

If K is **not cyclic**, put E=L∩Q(ζ_p) and H=Gal(L/E). Let P be a Sylow p-subgroup of H and d=|N_H(P)|/p. Then in *every* exact positive depth a the conditional natural prime density of erased witnesses is

    (p−1)/(p d),      d | (p−1).

In particular it is between 1/p and (p−1)/p, independent of depth. If K is cyclic but is not the degree-p subfield of Q(ζ_(p²)), the density is (p−1)/p in every depth. For that one exceptional cyclotomic field it is 1 at depth one and 0 at every greater exact depth.

To prove the noncyclic case, G' is normal, so its orbits on p points have equal size; they are either all singletons or one orbit of size p. If they are singletons G'=1, and a faithful transitive abelian group on p letters is regular and cyclic of order p: a point stabilizer fixes all points by commutation. Thus in the noncyclic case p divides |G'|. Since p divides |S_p| only once, |G/G'| is prime to p. Therefore the abelian intersection L∩Q(ζ_(p^∞)) has degree prime to p and is contained in Q(ζ_p), so equals E.

For any a≥1 and every cyclotomic Frobenius with exact depth a, restriction to E is the identity. The Galois group of the compositum with Q(ζ_(p^(a+1))) is the fiber product over E. By [Chebotarev](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf) every allowed cyclotomic Frobenius therefore gives the same uniform conjugacy-invariant count on H. Since each p-cycle generates one Sylow p-subgroup and each Sylow p-subgroup contains p−1 such cycles, the fraction is (p−1)/|N_H(P)|. The normalizer of a p-cycle subgroup on p letters has order p(p−1): identify the letters with F_p so it consists of affine maps. This proves the divisor claim. For cyclic K, its only possible nontrivial intersection with the cyclotomic tower is K itself, and there is only one degree-p subfield of this tower. If disjoint, the p-cycle fraction is the nonidentity fraction. If contained, Frobenius on K is nontrivial exactly at depth one.

## Both endpoints with the *same* arbitrary finite bank

Fix any finite bank of primes q≡1 mod p and any desired erase/keep pattern. Two degree-p fields can realize exactly that pattern while attaining opposite endpoint densities in every exact depth:

* **Lower endpoint 1/p.** Use a monic degree-p polynomial that is Eisenstein at every selected erased prime and splits with distinct linear factors at every selected kept prime. Impose Eisenstein also at an auxiliary prime outside the bank, and choose another auxiliary prime r≡1 mod p where the polynomial reduces to one irreducible quadratic and p−2 distinct linear factors. CRT realizes the coefficient conditions. The Galois group is transitive, contains a p-cycle by orbit-stabilizer and Cauchy's theorem, and contains a transposition by the reduction at r. A p-cycle and any transposition generate S_p: the conjugates of the transposition by the cycle give the edges of a connected graph on p vertices, and connected edge transpositions generate the full symmetric group. Its only possible nontrivial abelian intersection with Q(ζ_p) would be its sign field, since the conjugate transpositions generate and all have the same image in an abelian quotient. But at r that sign is nontrivial and cyclotomic Frobenius is the identity, excluding the intersection. Thus H=S_p and |N_H(P)|=p(p−1).
* **Upper endpoint (p−1)/p.** Take K=Q(∛u) when p=3, or in general adjoin the real p-th root of a positive integer u. Prescribe v_q(u)=1 at each erased prime, u≡1 mod q at each kept prime, and valuation one at a spare prime. Then x^p−u is Eisenstein where desired, and splits completely at the kept primes as they contain the p-th roots of unity in the residue field. Its Galois closure is K(ζ_p) with [K(ζ_p):Q(ζ_p)]=p (the degrees p and p−1 are coprime); hence H=C_p.

At p=3, x³+77x+546 and x³−14 both erase the conductor 7 and keep 13. The former is Eisenstein at 7, is x³−x mod 13, and has just one root mod 31 with nonzero discriminant there. The latter is Eisenstein at 7 and splits at 13. Their respective erasure fractions are 1/3 and 2/3 at every positive exact depth. Thus arbitrary local steering does not determine the asymptotic erasure law, even when both fields have the smallest degree capable of erasure. This only counts the cyclic Bockstein witnesses, not the analytic scalar section ring or an absolute-shtuka construction.

## Replay

Direct finite-field counts for the two cubics (including the bank and the sign test), and 657 unramified field/prime counts below 5000. Small-sample frequencies are not used in the proof.

```js
const replay=function replay(){
 const mod=(a,p)=>(a%p+p)%p,isPrime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
 const forms=[{b:77,c:546},{b:0,c:-14}];
 const hist=forms.map(()=>Array.from({length:6},()=>[0,0]));
 const roots=(b,c,q)=>{let n=0;for(let x=0;x<q;x++)if(!mod(x*x*x+b*x+c,q))n++;return n;};
 let odd=null,counts=0;
 for(let q=7;q<5000;q+=3)if(isPrime(q)){
  let a=0,t=q-1;while(t%3===0){a++;t/=3;}
  forms.forEach(({b,c},i)=>{if(!mod(-4*b*b*b-27*c*c,q))return;const n=roots(b,c,q);if(i===0&&n===1&&odd===null)odd=q;if(i===1&&n===1)throw Error("pure radical");hist[i][Math.min(a,5)-1][0]++;if(n===0)hist[i][Math.min(a,5)-1][1]++;counts++;});
 }
 for(const {b,c} of forms)if(b%7||c%7||c%49===0||roots(b,c,13)!==3)throw Error("bank");
 return {odd,hist,counts};
};
const r=replay();if(r.odd!==31||r.counts!==657)throw Error("replay");
```
