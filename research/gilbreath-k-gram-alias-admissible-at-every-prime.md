# All-prime admissible k-gram aliases with arbitrary first-failure delay

The [sharp synthetic k-gram alias](https://github.com/eliottcassidy2000/math/blob/07751e81d5f1768fc900ab22d63df4e72b8d505d/research/gilbreath-directed-k-gram-sharp-synthetic-blind-width.md) starts with a constant low tail; for k≥3 that particular tape is blocked modulo 3. The obstruction is not inherent to ordered k-gram inventories: **for every k≥2 and every prescribed positive delay d there are two positive half-gap tapes with identical directed k-gram multisets, identical pinned k-letter ends, identical span, and the same admissible translation class at every small prime in an explicit wheel. In fact each offset tuple is admissible at every prime. Their first local leading-one failure depths differ by exactly d.**

This width is larger than the sharp synthetic blind width. The construction is unconditional as a statement about admissible offset tuples. Under the usual prime-tuples conjecture for admissible linear forms it yields infinitely many pairs of actual consecutive-prime windows; that implication is conditional, and none of these windows is the wall anchored at 2.

## Ramp, plateau, pulse

Put L=2k+d−1 and let W be the product of the odd primes ≤2L+3. Start with the half-gap ramp
```
1,2,4,6,…,2W
```
then append L copies of 2W. Index from zero. Make two copies; raise the single plateau entry at j=W+k−1 in the first and j+d in the second by 4W. All k-grams meeting either pulse lie entirely in the plateau; each of the k positions of the pulse within a k-gram occurs once. The remaining k-grams agree in multiplicity, and the ends and span are unchanged.

In the unpulsed array the first entry is 1 at every depth: after one difference, all entries to its right are 0 or 2 and stay in that set. For a pulse at i, nothing reaches the leading entry before depth i. In its rightmost chain toward that entry, the first comparison sees 4W against a flat plateau; further unaffected left parents are zero until the cone reaches the ramp. At most W−1 such parents are nonzero, each at most 2. Thus at depth i−1 the right parent of the leading cell is at least 4W−2(W−1)>2, and the left parent is still 1. The first failure is exactly depth i. The [weighted seam warning](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/absolute-difference-seam-direction-versus-binary-erasure.md) is relevant here: retaining the pulse location alone does not justify this propagation; the bound on its surviving height does.

## Why every prime permits each tuple

The actual integer offsets double the half-gap tape. Through the end of the ramp, the offsets are the initial 0 and
```
2+2a(a+1),   0≤a≤W.
```
At an odd prime q≤2L+3, choose a starting residue s for which −2s−3 is a nonsquare and s≠0. Such a choice exists: at q=3 the sole nonsquare is not −3, and at every q≥5 one can avoid the at-most-one forbidden nonsquare −3. The polynomial s+2+2a(a+1) can then never vanish, since twice it equals (2a+1)²+2s+3. After the ramp every offset stays at its last residue, because the plateau step and the extra pulse offset are multiples of q. Both words share this choice of s at each wheel prime; take CRT if a common starting class is wanted. At 2 all offsets are even.

For any larger prime q, the ramp uses at most (q+1)/2 residues of the quadratic polynomial, plus the initial 0. There are at most L additional offsets. Since q>2L+3, this sum is strictly below q regardless of the pulse. This last bound is why checking only a finite wheel suffices here: the rest of the ramp is a quadratic image, not an arbitrary long tuple.

## Conditional consecutive realization

For either tape, reserve one distinct auxiliary prime larger than the span for each undesired odd position inside the window. Force the start by CRT so that this position is divisible by its reserved prime. No designated offset collides with one of those positions modulo its assigned prime. Together with the wheel residues, this gives one progression for the start. Its designated linear forms have no fixed prime divisor: outside the CRT modulus this follows from all-prime admissibility, and inside it follows from the reserved nonzero residues. The prime-tuples conjecture would give infinitely many starts with all designated forms prime; for sufficiently large starts every reserved position is composite. Thus the conditional windows really are consecutive. This does not establish primality or consecutivity unconditionally.

## Stronger form: joint admissibility at a fixed separation

[An independent 11-gap trigram example](https://github.com/eliottcassidy2000/math/blob/07537d57e0212366d3b74de95970f5d6ea633a47/research/littlewood-gilbreath-trigram-alias-common-all-prime-wheel.md) has a joint all-prime wheel. The ramp also has a joint version for **every k and d**. Replace W by the product of odd primes ≤8L+13 and put the second window at any positive separation D divisible by 2W and exceeding the common span. At wheel primes the common start residues still work. At 2 all offsets are even.

At a larger odd prime q, the two ramp images are contained in two translates of the full quadratic image (z²+3)/2. A point outside both images corresponds to simultaneous nonsquares x and x−2D. If 2D=0 modulo q the missing count is (q−1)/2. Otherwise the sum over all x of (1−χ(x))(1−χ(x−2D))/4 is (q−1)/4: the two linear character sums vanish and the cross sum is −1. For that cross sum, write the equation y²=x(x−2D) as (x−D−y)(x−D+y)=D²; there are q−1 ordered factor pairs. At most 1 in total in the indicator sum comes from the two zero arguments, so at least (q−5)/4 residues lie outside both images. Adding both initial points and both tails uses at most 2(L+1) extra residues, strictly fewer than (q−5)/4 because q>8L+13. Thus the **union** of the two translated designated sets is admissible at every prime.

Reserve composite positions in both disjoint windows simultaneously using distinct auxiliary primes greater than D plus the span. The prime-tuples conjecture applied once to the whole union then produces paired consecutive-prime windows at the *fixed* separation D. It is still conditional, and is not an unconditional actual-prime construction.

## Exact small replay

```js
const k=2,d=1,W=1155,L=2*k+d-1,j=W+k-1;
const board=t=>{
 const a=[1,...Array.from({length:W},(_,i)=>2*(i+1)),...Array(L).fill(2*W)];
 a[t]+=4*W; return a;
};
const A=board(j),B=board(j+d);
function gram(a){
 return JSON.stringify([a.slice(0,k),a.slice(-k),a.slice(0,1-k).map((_,i)=>a.slice(i,i+k).join(",")).sort()]);
}
function first(a){
 a=a.slice();
 for(let t=0,n=a.length;n;t++,n--){
  if(a[0]!==1)return t;
  for(let i=0;i<n-1;i++)a[i]=Math.abs(a[i]-a[i+1]);
 }
 return -1;
}
if(gram(A)!==gram(B)||first(A)!==j||first(B)!==j+d)throw Error("alias");
for(const a of [A,B])for(const q of [2,3,5,7,11,13,17,19,23,29,31]){
 let x=0;const R=new Set([0]);for(const g of a){x=(x+2*g)%q;R.add(x);}
 if(R.size===q)throw Error("inadmissible");
}
```
