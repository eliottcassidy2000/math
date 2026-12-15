# The marked degree-48 j-cover: monodromy and finite-field alias sizes

The [rational-fibre descent](https://github.com/eliottcassidy2000/math/blob/e4eb2b0fe6f4dd9cffc2679eadc9b553aead0913/research/marked-eight-torsion-complete-rational-j-fibers.md) gives one dihedral orbit over Q. Over finite fields the actual number of aliases depends on the determinant of Frobenius. It is not governed by the deck group alone.

## Identify the cover itself

Over a geometric generic elliptic curve identify E[8] with (Z/8)^2. The states of the marked moduli problem are pairs (P,T), with P of exact order eight and T∈E[2] outside ⟨4P⟩, modulo simultaneous sign. There are 48 primitive P, two choices of complementary T each, and the sign action is free. This gives a 48-point set X. The family of the earlier notes defines a rational map to this moduli curve, since its two points have those orders. The full-level modular description gives transitivity of SL₂(Z/8) on the markings: after sending primitive P to e₁, the stabilizer of e₁ can interchange 4e₂ and 4(e₁+e₂). Consequently the marked modular curve is geometrically connected of degree 48 over j. Our rational map t↦j also has degree 48, so the intervening map has degree one. This verifies the identification over Q, and after spreading out it holds over finite fields away from finitely many primes and the special j values. For the full-level component and Weil-pairing description see [Zywina and Voight, Appendix A](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/ell-adic-images-of-galois-for-elliptic-curves-over-mathbb-q-and-an-appendix-with-john-voight/D5BC92F9949B387570A7D764635B6AC8).

The geometric monodromy is SL₂(Z/8)/{±I}, order 192 (the quotient is by the two signs, not by the full center). In fact Γ(1) reduces onto SL₂(Z/8); a matrix acting trivially on X sends every primitive P to ±P, and applying that to e₁,e₂,e₁+e₂ forces the same sign on both coordinates. The arithmetic group is GL₂(Z/8)/{±I}, order 768: it contains the geometric subgroup and Weil pairing gives all determinants, with constant field Q(ζ₈). A geometric point stabilizer is the image of the unipotents with even upper-right entry, order four; the deck group of order eight from the earlier note is not the group of the Galois closure.

## Frobenius counts and prime-by-prime constraints

For an ordinary *j-value* here meaning only j≠0,1728 (no ordinary-reduction assumption), use any elliptic model with that j. A quadratic twist negates its Frobenius and does not affect the quotient action on X. Its determinant is p mod 8. The number of rational points of the t-fibre is the number of Frobenius-fixed sign classes. Counting the elements of each determinant coset of GL₂(Z/8)/{±I} that give each fixed-point count yields:
```
det mod 8     0    8   16   48
1           176   12    3    1
3           168   24    0    0
5           174   12    6    0
7           180    0   12    0
```
Each row totals 192. In particular a nonempty generic fibre at p≡7 mod 8 has **exactly sixteen** rational parameters, at p≡3 it has **exactly eight**, and at p≡5 either size can occur. At p≡1 the 48-fold fibre is possible. Over F_p in a fixed one of the four residue classes, the corresponding proportions among j-values tend to the entries divided by 192: the finite-field Chebotarev count for this fixed cover gives row proportions with O(p^(−1/2)) error after excluding branch points. This makes the listed possibilities eventually attained in each residue class; no claim is made that every listed possibility occurs at each small prime.

A direct check at the seminar quartet (101,103,107,109) gives counts (non-branch j with zero, eight, sixteen parameters) of (90,6,3), (95,0,6), (92,13,0), (97,7,3), respectively. The first two moments of an unmarked binary observation would not distinguish why the 103 row can have no eight-fold fibre, whereas the determinant coset and the marked set do.

## Reproducible full group count

```js
const m=x=>x&7, X=[];
for(let x=0;x<8;x++) for(let y=0;y<8;y++){
  if(!(x%2||y%2)||8*x+y>8*m(-x)+m(-y))continue;
  for(let u=0;u<=4;u+=4)for(let v=0;v<=4;v+=4)
    if(m(x*v-y*u))X.push([x,y,u,v]);
}
let table={};
for(let a=0;a<8;a++)for(let b=0;b<8;b++)
for(let c=0;c<8;c++)for(let d=0;d<8;d++){
  let D=m(a*d-b*c);if(!(D&1))continue;
  let n=X.filter(([x,y,u,v])=>{
    let U=m(a*x+b*y), V=m(c*x+d*y);
    return ((U===x&&V===y)||(U===m(-x)&&V===m(-y)))
      &&m(a*u+b*v)===u&&m(c*u+d*v)===v;
  }).length;
  const row=table[D]??={};row[n]=(row[n]??0)+1/2;
}
console.log(X.length,table);
```

Archive comparisons: [coherent Frobenius witness traversal](https://github.com/eliottcassidy2000/math/commit/04ee94c4c080e512f483082bc2b3c2c8181d2a9a) likewise keeps the actual witness frame; [the cap-two interval projection](https://github.com/eliottcassidy2000/math/commit/0bc6e4d51aa030fda6179bde180a0fdefaacaced) contrasts dropping hidden coordinates after a sufficient read with dropping them beforehand; [Paley cross-block stabilizers](https://github.com/eliottcassidy2000/math/commit/eb63f6b24d11e18c4d6c6da028d6c749b0c1440d) give a different arithmetic setting in which a marked subgroup detects a deeper comparison. No absolute-shtuka claim is made.
