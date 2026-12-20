# The full ordinary jet Smith spectrum is a straight Ferrers problem

This extends [Weil's exact three-jet and unit-range formula](https://github.com/eliottcassidy2000/math/blob/5803af143744ae99b2e47ce8423b4681d5ade3e2/research/weil-bsd-ordinary-three-jet-block-all-precision-smith.md) and [Hadamard's corner bounds](https://github.com/eliottcassidy2000/math/blob/a3efd343ff4a1896c246fb8ed1be62a57249fd83/research/hadamard-bsd-ordinary-shortening-carry-free-smith-spectrum.md). It complements [Gauss's short-jet vanishing criterion](https://github.com/eliottcassidy2000/math/blob/102209c66879d141b477551b68a8a43222052e68/research/gauss-bsd-ordinary-short-jet-exact-intrinsic-cutoff.md) by computing every invariant factor, also in the carry range and with more jets than the residue characteristic.

## Exact determination

Fix a DVR with rational prime q as uniformizer, a t-jet packet R[g]/(g^t), and K ≥ 0. In the usual basis, multiplication by (q+g)^K has entry binom(K,i-j) q^(K-i+j), interpreted as zero unless 0 ≤ i-j ≤ K. Its dual has the same Smith factors. For 1 ≤ r ≤ t, the valuation of the r-th determinantal divisor is

    d_r = min over straight partitions nu inside (r columns) × (t-r rows)
              [rK - |nu| + v_q(s_nu(1^K))].

Ignore zero Schur values; the empty partition always qualifies. Equivalently, scan only minors in the first r columns. For an explicit arithmetic formula use the hook-content product: each cell (i,j), with indices starting at 1, contributes v_q(K+j-i)-v_q(hook(i,j)) to the valuation when the partition has at most K rows. The Smith factors have exponents d_r-d_(r-1), with d_0=0. Thus the precision-D length is the sum of the positive parts of D minus those exponents.

## Proof: straighten the address without losing the minimum

Write any r-subsets of row and column addresses in descending order as A_i, B_i, with i=1,...,r. Put lambda'_i=A_i-(r-i), mu'_i=B_i-(r-i). These are conjugate partitions in the stated rectangle. If lambda fails to contain mu the minor vanishes: at the first descending index where A_i<B_i there are too few rows large enough for the corresponding largest columns in the lower triangular matrix.

Pull the uniformizer factors from rows and columns over the fraction field. The remaining entry is elementary symmetric e_(A_i-B_j)(1^K)=binom(K,A_i-B_j). Since A_i-B_j=lambda'_i-mu'_j-i+j, dual Jacobi–Trudi identifies the minor exactly as q^(rK-|lambda/mu|) s_(lambda/mu)(1^K). A nonzero determinant has a nonzero entry permutation, hence the displayed q exponent is nonnegative even for K<t-1.

The [Littlewood–Richardson expansion](https://www.numdam.org/item/10.5802/alco.192.pdf) writes the skew Schur function as a nonnegative integer combination of straight s_nu with |nu|=|lambda/mu| and nu contained in lambda. The containment follows from symmetry of the two factors in the Littlewood–Richardson coefficient and the ordinary containment rule. Every coefficient is integral and all terms carry the very same power of q, so no skew address can have valuation lower than every straight term. Conversely every straight shape in the rectangle is realized by taking the first r columns (mu empty). Equality of minima follows. This is an ideal-generation statement, not just a bound for a chosen minor.

The archive's [arbitrary Ferrers tournament Hall profile](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/05-knowledge/results/tournament_ferrers_hall_arbitrary_profile_ballot_determinant_20261210.md) also makes binomial determinants from monotone endpoint addresses via nonintersecting paths. It is the same geometric matrix mechanism, but its flag varies by row and counts selected Hall addresses. The straightening argument here needs the common unflagged specialization; it does not assert the Hall matrices have this Smith spectrum.

## The corner can be strictly wrong

For q=2, t=3, K=7, and r=2, the three first-column-pair addresses (0,1), (0,2), (1,2) have valuations 14, 13, 14. The middle one is strictly better than both the empty and full rectangles. Hence the complete spectrum is (5,8,8), whereas the bottom-left choice gives the wrong second determinantal valuation 14. At q=5 the original four- and five-power spectra are (2,5,5) and (4,5,6), as in Weil. At a monomial ramified coordinate the residue-class splitting of [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/ba367cdfaf155b3b85f55986ca11b5d6257b9c52/abstract-concepts/bsd-ordinary-block-ramified-jet-clocks.md) applies this formula to each shorter packet.

## Replay

This independently compares all minors with only straight addresses on 364 matrices (1,456 determinantal orders). Wrap the snippet in a function or replace the final return with a print call.

```js
const C=(n,k)=>{if(k<0||k>n)return 0n;let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v};
function inds(n,r,l=0,p=[]){if(!r)return [p];let a=[];for(let i=l;i<=n-r;i++)a.push(...inds(n,r-1,i+1,[...p,i]));return a}
function det(M){if(!M.length)return 1n;let v=0n;for(let i=0;i<M.length;i++)if(M[0][i])v+=(i%2?-1n:1n)*M[0][i]*det(M.slice(1).map(x=>x.filter((_,j)=>j!==i)));return v}
function val(x,q){if(!x)return Infinity;let a=0;while(x%q===0n){a++;x/=q}return a}
function check(q,k,m){q=BigInt(q);let out=[],corn=[];for(let r=1;r<=k;r++){const I=inds(k,r);let full=Infinity,straight=Infinity,rect=Infinity;for(const A of I)for(const B of I){const d=det(A.map(i=>B.map(j=>C(m,i-j))));if(!d)continue;let v=r*m+A.reduce((s,i,h)=>s+B[h]-i,0)+val(d,q);full=Math.min(full,v);if(B.every((j,h)=>j===h)){straight=Math.min(straight,v);if(A.every((j,h)=>j===k-r+h))rect=v}}if(full!==straight)throw Error([q,k,m,r,full,straight]);out.push(full);corn.push(rect)}return {out,corn}}
let n=0,rank=0,ex=null;for(const q of [2,3,5,7])for(let k=1;k<=7;k++)for(let m=0;m<=12;m++){const a=check(q,k,m);n++;rank+=k;if(!ex&&m>=k-1&&a.out.some((x,i)=>x<a.corn[i]))ex={q,k,m,...a}}return {n,rank,ex,controls:[check(5,3,4),check(5,3,5)]};
```

**Scope.** This computes the intrinsic ordinary multiplication matrix. It does not replace a common-source test for the actual mixed-family maps or a proof of their reduced endpoint embedding.
