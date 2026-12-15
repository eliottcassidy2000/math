# A fixed wheel permits anchored moment aliases with every gap bounded

The [small-gap collar](https://github.com/eliottcassidy2000/each-problem/blob/db548f1287861b66bd3a316f6a16e389a4911e65/gilbreath/anchored-moment-alias-minimal-fake-gap-and-wheel-collar.md) postpones the large arithmetic ramp. It is possible to eliminate the ramp altogether if only a **fixed** wheel must be passed: a constant tail and one negative two-unit pulse suffice. Both tapes have maximum gap bounded independently of the dyadic depth. This replaces the growing arithmetic suffix in the [arbitrary-prefix pulse construction](https://github.com/eliottcassidy2000/math/blob/1555c93367c7b0572e8f5f659a2dff5115c2d084/research/gilbreath_moment_alias_after_arbitrary_true_prime_prefix_20261215.md), at the cost of dropping tail admissibility for all primes simultaneously. The finite residue requirement and the unbounded prime test are different, as in the archive's [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md).

**Claim.** Given a fixed finite prime wheel, a prescribed true initial prime prefix, a positive modulus M, and m≥1, there exist two increasing gap tapes at every sufficiently large dyadic depth with the following properties. They retain the prescribed prefix, first deviate at a gap 2 to a composite wheel unit, and all later labels remain wheel units. Their gaps agree pointwise modulo M and in indexed moments 0 through m−1. All gaps are bounded by a constant independent of depth. Their apices are 1 and an odd integer larger than 1.

## Constant-suffix construction

Take the same genuine endpoint q and first false label q+2 as in the small-gap-collar construction: for the product P of the odd wheel primes, choose q≡−1 mod P and q≡−2 mod an auxiliary odd prime b not in the wheel, via CRT and Dirichlet's theorem as in that construction. Extend the actual prime prefix through q and append the composite q+2. Let j be the number of fixed gaps through that label. Take the next gap to be C−2, followed by constant gaps C, with C a positive multiple of 2P. This *negative* pulse is essential if the wheel contains 3: it returns the residue to q, rather than trying to keep q+4 a unit as well. The baseline first difference row has rightmost nonzero entry 2 at column j. The finite-support cooling lemma then eventually bounds every cell by 2, so the baseline apex is 1 by parity.

Let L=2^m−1 and let c be the coefficient list of
```
x^(n−L) ∏_(a=0)^(m−1) (1−x^(2^a)).
```
It has coefficients in {−1,0,1}, leading coefficient ±1, and the first m moments vanish because of the root at 1. Choose an even multiple δ of PM larger than 2^(j+L+2)+1, and choose C>δ+2. Modify gaps by δc. This preserves residues, wheels and moments; every nonfrozen gap is at most C+δ. The choices depend on the prefix, wheel and edit order, but not on n.

At all columns >j, the first absolute difference of the modified row equals δ times the first absolute difference of c because the baseline suffix is constant. This exact matching persists in those columns. Compare the rows at t=n−L−j−1, after baseline cooling but before the edit reaches any column ≤j. There the comparison error is at most 2 on the left, zero elsewhere. Each subsequent fold at most doubles the largest error, so the final discrepancy from δ times the proxy apex is at most 2^(j+L+2). Over F₂, the depth-n dyadic apex of c reads c0+c_n=1. Its integer apex is therefore at least one, so the modified apex exceeds one. Both actual apices are odd since only the first gap is odd.

## Exact sample and the discarded hypothesis

Keep every true prime through 89, replace the next by 91, then use gap 268 followed by 270. Take wheel {3,5}, modulus M=16, and m=2. The edit at the end is 240 times (1,−1,−1,1). At depths 256 through 2048 the apices are 1 and 209, and **none of the gaps exceeds 510**.

Outside the designated wheel, this constant-gap construction is not globally admissible: for a prime not dividing C, a sufficiently long unedited stretch runs through all its residue classes. It likewise does not make the suffix prime or consecutive. This is why the result does not contradict the [growing mean-gap obstruction for globally admissible tapes](https://github.com/eliottcassidy2000/math/blob/8a696ab80dff480bd2767c4d29f55885066659ea/research/gilbreath-owner-certificate-directed-edge-covering-radius.md) or decide Gilbreath.

```js
const P=15,M=16,C=270,d=240;
function prime(x){for(let a=2;a*a<=x;a++)if(x%a===0)return false;return x>=2;}
const L=Array.from({length:88},(_,i)=>i+2).filter(prime);L.push(91);
const g=L.slice(1).map((x,i)=>x-L[i]),j=g.length;
function apex(x){for(let t=x.length-1;t;t--)for(let i=0;i<t;i++)x[i]=Math.abs(x[i+1]-x[i]);return x[0];}
for(const n of [256,512,1024,2048]){
 const a=Array.from({length:n+1},(_,i)=>i<j?g[i]:C-(i===j?2:0));
 const b=a.slice();[1,-1,-1,1].forEach((v,i)=>b[n-3+i]+=d*v);
 for(let k=0;k<2;k++)if(a.reduce((s,x,i)=>s+(b[i]-x)*i**k,0))throw Error("moment");
 for(const z of [a,b]){
  let ell=2;for(let i=0;i<z.length;i++){
   if(z[i]<1||z[i]>510||(b[i]-a[i])%M)throw Error("gap");
   ell+=z[i];
   if(i>=j-1&&(ell%3===0||ell%5===0))throw Error("wheel");
  }
 }
 if(apex(a)!==1||apex(b)!==209)throw Error("apex");
}
```
