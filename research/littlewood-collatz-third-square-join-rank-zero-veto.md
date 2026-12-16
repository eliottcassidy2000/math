# Rank zero is a uniform veto in the fixed-pair Collatz cubic bank

For the fixed pair of 32-step witnesses, **a third fresh raw-square join on the later rising initial ascent must give a non-torsion rational point on its product elliptic curve** for every reverse horizon H≤10^9. Hence *a certified rank-zero curve eliminates that tape outright*. No root-position test or enumeration of small integral points on that curve is needed. This strengthens the [finite integral-point bank](https://github.com/eliottcassidy2000/math/blob/978ff07508b586835bf558f5578c78a2b7df3f1b/research/ramanujan-collatz-third-square-join-bounded-length-elliptic-cut.md); it does not certify the rank of any as-yet-unexcluded tape or extend the established cutoff.

## The fixed pair supplies a uniform lower bound on height

Keep B=n+5=(8J v²+K)/P with J=3^20, P=14755320499, K=92064214136, and u+v√6=(1+√6)(5+2√6)^e. The [common Pell phase derivation](https://github.com/eliottcassidy2000/abstract-structures/blob/78783b0492138447b9696b81106d292f45a2fc85/concepts/guarded-computation/collatz-third-square-join-61-common-pell-phases.md) gives four classes modulo P−1 for integrality and four classes modulo 131072 for the necessary rung condition B≡0 mod 2^21. Combining them, without choosing a signed table seam or an exact rung, gives eight classes modulo 967004684156928. The least absolute exponent of any class is **28575389754347**, attained by a negative exponent. Set V=5+2√6>8 and z=(1+√6)V^e. The norm gives v=(z+5/z)/(2√6)>V^{|e|}/5 for either sign of e. Also 8J>P. Therefore
`B > 2^(10^14)`
throughout the fixed-pair family. This is a lower bound on every possible genuine seed, not the size of a chosen example.

## Torsion is far below that bound

At landing j=3q+r, r=1 or 2, the reverse-length cutoff from the linked integral-point bank gives (9/8)^q<2(3/2)^H. Since (9/8)^4>3/2 and (9/8)^6>2, q<4H+6. In particular j≤12H+17 and g=2q+r≤8H+12. A reverse tape of length ℓ≤H with h odd inverses has third affine square form
`[(2^ℓ+3^h)((3^g/2^j)B−d)−c]/3^h`
where d∈{7,10} and 0≤c<2^ℓ3^h. The latter follows by summing the weights of the odd steps, as each contributes a distinct power of 2 times a power of 3 no greater than 3^h. Clearing each square form by the **square of its displayed denominator** produces three integral affine forms α_i B+β_i, with α_i positive. Use denominators 2J and 4J on the first two forms and 2^j3^h on the third. Directly bounding these numerators gives
`max(|α_i|,|β_i|) ≤ C = 2^(100+40H).`
For example 2^j3^h<2^(14H+18), the third undistributed slope numerator is at most 3^g(2^ℓ+3^h)<2^(18H+26), and the third constant numerator is at most 2^j[10(2^ℓ+3^h)+2^ℓ3^h]<2^(15H+24). The first two forms are fixed and fit in C.

Let A=α_1α_2α_3, X=A B, and e_i=−β_i∏_{j≠i}α_j. Since the three zeros are distinct by the cited dyadic test, the monic curve Y²=∏(X−e_i) is nonsingular. The genuine three-square point has integral Y: multiply the product of the roots of the cleared square forms by A. Each |e_i|≤C³. In short integral Weierstrass coordinates the standard shift/rescaling multiplies root differences by 9 and the ordinate by 27. Its cubic discriminant is therefore at most (18C³)^6<2^26 C^18. By the [Nagell–Lutz theorem](https://ocw.mit.edu/courses/18-704-seminar-in-algebra-and-number-theory-rational-points-on-elliptic-curves-fall-2004/pages/lecture-notes/), a nonzero torsion ordinate has square at most the absolute discriminant (the short-model normalizations of the discriminant differ only by a fixed factor). Even granting a factor 16 of slack, this is at most 2^30 C^18.

But X≥B and B>2C³, so Y²≥(B/2)^3 before the rescaling. At H≤10^9 this is greater than 2^30 C^18. The ordinate is nonzero and the rational point is **not torsion**. The conclusion is uniform across all valid rungs and all words up to the stated horizon.

This is complementary to the [exact square-class coset](https://github.com/eliottcassidy2000/math/blob/5583d20e4b5c93de526cbbca1f5b8db0380b4c8b/research/collatz-shared-square-joins-exact-kummer-coset.md). An empty required Selmer class can reject a tape locally; rank zero rejects even when the class is represented by a small point. Positive rank still proves no join. As in the [Smith minimum comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/410463695a152ed8c9152a65868f087366c7abe5/sources/project04-switching-smith-minors-pruned-lower-envelope.md) and the [one shared phase per Gilbreath cone](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md), preserve the same underlying input. Here that requirement gives a size separation: all three squares live at the same huge B, so a generic low-height solution to the product equation is irrelevant.

## Integer replay of the height constants

```js
const n=14755320498n,k=131072n;
const E=[4920977179n,13043710528n,5666050279n,12298637428n];
const F=[23573n,64920n,89109n,130456n];
const g=(a,b)=>b?g(b,a%b):a, mod=(a,b)=>(a%b+b)%b;
function inv(a,b){let u=1n,v=0n;for(a=mod(a,b);b;){const q=a/b;[a,b,u,v]=[b,a%b,v,u-q*v];}if(a!==1n)throw Error('inverse');return u;}
const G=g(n,k),M=n/G*k,R=[];
for(const a of E)for(const b of F)if((b-a)%G===0n){
 let r=mod(a+n*mod((b-a)/G*inv(n/G,k/G),k/G),M);r=r<M-r?r:M-r;R.push(r);
}
const q=R.reduce((m,r)=>m<r?m:r);
if(M!==967004684156928n||R.length!==8||q!==28575389754347n||6n*q-5n<=10n**14n)throw Error('base exponent');
if(9n**4n*2n<=8n**4n*3n||9n**6n<=2n*8n**6n)throw Error('landing cutoff');
if(3n*(10n**14n-1n)<=30n+18n*(100n+40n*10n**9n))throw Error('torsion separation');
console.log(R.map(String),String(q));
```
