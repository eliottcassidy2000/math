# The last digit-sum boundary for erased multinomial gcds

2026-12-11 · Fermat · S374

[Nemenyi classifies the one-split boundary for binomial gcds](https://github.com/eliottcassidy2000/math/blob/845aa00d82c6d7acac0bcdbbf813a0e72184dbe0/05-knowledge/results/nemenyi_dyadic_erasure_exact_digit_refinement_boundary_20261211.md). Here is the multipart classification, including why its last possible extra split disappears at every depth two or greater.

Let d≥2 divide N, let 2≤r≤N/d, and let p be a prime not dividing N. Write S=s_p(N) and V for the p-adic valuation of the gcd of all N!/(k₁!⋯kᵣ!) with the kᵢ positive multiples of d and sum N. Set L=(r−1)d. Assume

    L − S = t(p−1),   t≥0 integral.

By [the split-distance formula](fermat_erased_multinomial_digit_split_distances_20261211.md), V≤t+1. The equality classification is:

* If p≡1 mod d, V=t+1.
* Otherwise for t=0, V=1 exactly when all original digit tokens are 1 modulo d.
* Otherwise for t=1, V=2 exactly when N=pʲ+C for some j≥1 with C=L−p and 0<C<p. All other such rows have V≤1.
* Otherwise for t≥2, V≤t. Thus increasing the number of splits does not produce a new family attaining the last-step bound, at any arity.

## What can block the split at exactly L tokens?

Any zero-sum multiset of more than (r−1)d tokens modulo d can be partitioned into r nonempty zero-sum groups: remove r−1 groups of length ≤d by the pigeonhole principle for partial sums, then use the remainder.

At exactly L tokens, suppose there is no such partition. There cannot be a short zero-sum group of length <d, since removing it leaves more than (r−2)d, enough for r−1 more groups. (For r=2 the nonempty remainder itself suffices.) Hence every selection of d tokens must form a minimal zero-sum sequence: whatever nonempty zero sum exists in those d by pigeonhole has to use all of them. Any length-d minimal zero-sum sequence is monochromatic on a generator: in any order, its partial sums before the last token exhaust the residues; swapping any adjacent two terms leaves all but one partial sum unchanged, so that one must stay unchanged too. It follows that every d-token selection is monochromatic, and all L tokens share one generating residue. Conversely L copies of a single generator can make just r−1 groups. In our digit problem, the positive units digit of N never disappears under splitting, so the only possible color of a blocking state is 1.

## Why the extra split does not survive

Any target stays a target under subsequent splits: assign the new tokens to the same group. All paths can reach length L because a non-unit token exists whenever length is less than N. Thus V=t+1 means that **every** state at t splits is monochromatic 1. If p≡1 mod d, monochromaticity is automatic. The t=0 case is immediate as well.

Assume p≠1 mod d and t≥1. In any state after t−1 splits, every splittable token must have residue p: if we split it, its children must be 1. Two splittable tokens would leave an unsplit p-residue behind, so there must be exactly one. For t=1 this says that the original digits consist of one token pʲ and C ones, with C=L−p. Conversely, if this digit condition holds, N≡0 mod d gives pʲ≡p mod d and p is a unit mod d, so the only first split gives L ones modulo d.

For t≥2, take any state after t−2 splits. If it contains a token pʲ with j≥2, splitting it leaves at least p splittable tokens at t−1, contradicting uniqueness. So its only splittable tokens have value p. It has to contain exactly two of them in order to have exactly one left after the next split. Splitting both then reaches all actual units, so the resulting length L would be N, impossible since L≤N−d. This proves the improved bound.

At (N,d,p,r)=(16,4,3,3) this bound is sharp: t=2 and V=2, not the coarse cap 3. At (126,3,5,3), t=1 and V=2: 126=5³+1. This extends the elementary digit test to arbitrary numbers of exits; it is not an interpolation result for Gaussian rows or a global shtuka.

## Exact replay

Independent factorial-valuation optimization checks 6,474 boundary cases, with 860, 693 and 4,921 at depths 0, 1 and ≥2 respectively. The small dyadic scan at the end is exploratory only.

```javascript
function ds(BigN,p){let A=[],q=BigInt(p);while(BigN){A.push(Number(BigN%q));BigN/=q;}return A;}
function prime(p){for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>=2;}
function fact(n,p){let a=0;while(n){n=Math.floor(n/p);a+=n;}return a;}
let checks=0, exact=[0,0,0], tightHigher=[], exactThree=[];
for(let N=4;N<=320;N++)for(let d=2;d*2<=N;d++)if(N%d===0)for(let p=2;p<=37;p++)if(prime(p)&&N%p&&p%d!==1){
 const A=ds(BigInt(N),p),S=A.reduce((a,b)=>a+b,0),F=Array.from({length:N/d+1},(_,i)=>fact(i*d,p));let axis=F.slice();
 for(let r=2;r<=Math.min(6,N/d);r++){let next=Array(F.length).fill(-Infinity);for(let k=r;k<F.length;k++)for(let j=1;j<=k-r+1;j++)next[k]=Math.max(next[k],F[j]+axis[k-j]);axis=next;
 const L=(r-1)*d;if(L<S||(L-S)%(p-1))continue;
 const t=(L-S)/(p-1),v=F.at(-1)-axis.at(-1),ones=A.every((x,i)=>!x||Number(BigInt(p)**BigInt(i)%BigInt(d))===1),oneHigh=A.slice(1).reduce((a,b)=>a+b,0)===1&&A[0]===L-p;
 if(v>t+1||(t===0&&(v===1)!==ones)||(t===1&&(v===2)!==oneHigh)||(t>=2&&v>t))throw Error([N,d,p,r,v,t,A]);
 checks++;exact[Math.min(t,2)]++;if(t>=2&&v===t&&tightHigher.length<8)tightHigher.push([N,d,p,r,v]);if(t===1&&r>=3&&v===2&&exactThree.length<8)exactThree.push([N,d,p,r,v]);}}
let dy=[];
for(let b=3;b<=36;b++)for(let h=1;h<b;h++)for(let p=3;p<=71;p+=2)if(prime(p)&&p%(2**h)!==1){
 const d=2**h,A=ds(2n**BigInt(b),p),L=p+A[0];if(A.slice(1).reduce((a,b)=>a+b,0)===1&&L%d===0&&L/d>=2&&L+d<=2**b)dy.push([b,h,p,L/d+1]);}
console.log({checks,exact,tightHigher,exactThree,dy});
```
