# Two cells, earliest depth: the fixed-span Gilbreath next bit

Builds on [Gauss's designated-row theorem](https://github.com/eliottcassidy2000/math/blob/779d0434ed9596bf0d411fdc7f779c1a11b26990/research/gilbreath-fixed-span-rule90-sharp-next-bit-read-budget.md), but allow the two reads to be in **different** rows. Keep the ordered odd addresses modulo 2M, their fixed span, and the full comparison chamber. In this model the apex bit missing from mod M is a binary linear functional.

Let there be n half-gaps. Raw address bits (row zero) are not allowed; row 1 is the first row of half-gaps. Write H for the largest power of two at most n, b=n−H, and L=2^v₂(n). The minimum depth cap for computing the missing bit with **at most two** cell reads is:

- **0** for n a power of two (no read is needed);
- **max(1,L/2)** for n=3L;
- **b** in every other case.

Thus the counts at **16,17,18** really give three different permissions: no higher read, two first-row edge reads, and two second-row reads, respectively. In the 12-half-gap case the one-read shortcut is at row 4, but **two row-2 reads already suffice**, and nothing at row 1 can replace them. The row-2 cell starts are 4 and 6 in zero-based positions. This is an edge/row switch, not an equality of the integers 16,17,18.

## Proof

Work in F₂[X]. Gauss's endpoint quotient says that to compute the bit the XOR of selected stencils must equal one of the two target polynomials P=(1+X)^n and Q=P+1+X^n. The same requirement holds for a two-read adaptive protocol on its zero-answer branch, because otherwise a chamber perturbation in the joint kernel changes the goal bit. Each permitted cell is (X^i(1+X)^r), r≥1.

**Full target P.** Unless one reads the apex itself, a two-cell formula for P needs one cell starting at 0 and the other ending at n. Unequal row depths would give X=1 valuation equal to the smaller depth, impossible. Thus they are in a common row r and their sum is ((1+X)^r(1+X^{n-r})). This equals P iff n−r is a power of two. The least such r is b when b>0, giving the general upper bound.

**Endpoint-reduced target Q.** For non-power n, Q's support consists of two clusters in [L,b] and [H,n−L], via ((1+X)^n=(1+X^H)(1+X)^b). The lower cluster has odd cardinality, as does the upper. To improve on b use both depths <b. The two support starts must be different, since if they agree the entire XOR spans less than b and cannot cover the extent n−2L≥b. Likewise the support ends must be different. Thus one cell starts at L, the other ends at n−L, whether or not they are in the same row.

If H−b>L, then H−b≥3L because its quotient by L is odd. The target span H+b−2L exceeds 2b, so the two shorter support intervals are disjoint. The cell starting at L ends before H, while the cell ending at n−L begins strictly above b. That would realize the odd-cardinality lower cluster by one positive-row stencil, whose cardinality is always even. Impossible.

If H−b=L, then n/L is one less than a power of two, and Q consists of *all* interior multiples of L. For H≥4L, the second cell begins strictly above b≥3L. The first must cover b, so r₁≥b−L; with r₁<b this fixes floor(r₁/L)=H/L−2, an even integer. Its coefficient at 2L (offset L from its start) is therefore zero, by Lucas's theorem. But the target contains 2L and the second cell cannot reach it. Impossible.

This leaves n=3L. There Q=X^L+X^(2L), giving one cell in row L. For a two-cell improvement below L, the depths again must agree (otherwise the X=1 valuation is too small). Their starts differ by d=L−r. The equality requires ((1+X)^r(1+X^d)=(1+X)^L), so d is a power of two. The largest usable d below L is L/2, giving the formula; when L=1 the row-1 read is already earliest.

This is exact inside the comparison-chamber model; no assertion is made that arbitrary perturbation bits arise from genuine consecutive primes. The sparse leading-terminal interval proof is a different certificate, since there one retains a fixed genuine prefix.

```javascript
function solve(n){
 const top=(1n<<BigInt(n))|1n, A=Array.from({length:n}).reduce(x=>x^(x<<1n),1n);
 if(A===top)return 0;
 const seen=new Set();let b=1n;
 for(let r=1;r<n;r++){
  b^=b<<1n;
  for(let i=0;i<=n-r;i++){
   const X=b<<BigInt(i);
   if(X===A||X===(A^top)||seen.has(A^X)||seen.has(A^top^X))return r;
   seen.add(X);
  }
 }
}
let count=0;const rows=[]
for(let n=2;n<=128;n++){
 const H=2**Math.floor(Math.log2(n)),b=n-H,L=n&-n;
 const want=n===3*L?Math.max(1,L/2):b;
 const found=solve(n);if(found!==want)throw Error([n,want,found]);count++;
 if([6,12,16,17,18,24,28].includes(n))rows.push([n,found])
}
return {count,rows}
```
