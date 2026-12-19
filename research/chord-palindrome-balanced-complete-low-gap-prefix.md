# The first m−1 balanced palindrome gaps and their exact pruning law

Take half-words of length 2m, weight m, first bit 1, with the ordinary palindrome Hamilton count, m≥5. Read consecutive labels in binary order, or equivalently consecutive counts in reverse order. Put q=2^(m−2). The m−1 smallest adjacent gaps, in increasing order, are
```
12q−6·2^j−2     (j=m−2,m−3,...,1),
12q−10           (j=0).
```
Each occurs once. The least gap across a nonunit change of the binary address is 15q−12, also unique, and is the next adjacent gap. In particular with at most e deletions, 0≤e≤m−2, the sharp best minimum count separation is gap number e+1 in the displayed list. Both fixed collars preserve the result. This extends [Euler's one-deletion guarantee](./chord-palindrome-balanced-second-rounding-gap.md).

## Locate the first nonunit change precisely

Use the previous [pivot and cost notation](./chord-palindrome-balanced-sharp-rounding-distance.md), so a consecutive balanced change is L 0 1^a 0^b to L 1 0^(b+1) 1^(a−1); z is the numeric value of L without its leading bit, and B=2z+1. For a≥2, the even-address increments after the pivot supply cost ≥3B·2^(2a+b−2).

* If a=3, m≥5 gives B≥(3/4)·2^(m−3). The bound is at least 18q. If a≥4, B≥2^(m−a−1) gives at least 24q.
* If a=2, b≥1, the bound is at least 24(q−1)>15q−12. When a=2,b=0 the gap is exactly two integer increments. The pivot costs 3B−1+2d with d the last bit of L, and the following even address costs 12B+2. Thus the sum is 15B+1+2d. Its unique minimum chooses z=q/2−1 (the lowest m−3 bits all set, d=1), giving 15q−12.
* If a=1,b≥2, the first elementary increment alone costs ≥6(z·2^(b+1)+2^(b−1))+2 ≥48(q−1)+14. When a=1,b=1 the gap has two elementary increments. The first has y=8z+2, r=0, and last unchanged bit 1. Its cost is 24z+10=12B−2. The pivot costs 3B−1+2d. The sum is at least 15(2q−1)−3>15q−12.

These cases prove the unique least nonunit gap.

## All unit steps below that cutoff

A unit step is L01 to L10. Its cost is 6z+2+2(z mod 2); z has m−2 ones. If z occupies bit m−1 or higher (counting from bit 0), then z≥2^(m−1)+2^(m−3)−1=5q/2−1. The resulting cost, increasing with z, is ≥15q−2. Otherwise z has m−2 ones in m−1 sites, so it is 2^(m−1)−1−2^j for exactly one j in 0,...,m−2. Substitution gives the displayed list. Strict order includes the final j=0 correction from the parity bit. These adjacent pairs are mutually disjoint: their smaller labels end 01 and their larger ones end 10.

## Why pruning cannot create a cheaper gap

To remove the first e+1 adjacent gaps one must touch e+1 disjoint pairs of addresses. Conversely select one endpoint from each of the first e pairs. The new adjacent gaps are sums of old ones; any sum covering multiple old gaps includes at least one old gap not among the first m−1, since those edges are disjoint. Thus no new sum can dip below the first surviving small gap. The optimum after e removals is exactly the (e+1)-st gap for 0≤e≤m−2. The next case can interact with the first nonunit pair, so do not extrapolate the disjoint-pair argument indefinitely.

## Three adjacent archives

- [Terminal-gap min-plus register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/terminal-gap-wheel-minplus.md): the local expensive move depends on which side of the marked seam is kept. The increment here is binary, not a prime-wheel restriction.
- [Corrected span trit](./gilbreath-cap14-one-corrected-span-trit-mixed-faults.md): its low-distance conflict graph needs coloring. Here separation after deletions is a vertex-cover problem and the initial conflicts literally form a matching.
- [Finite fourth-layer cancellation](./chord-disk-hamilton-finite-ceiling-fourth-layer-cancellation.md): exact constants after subtraction matter at a different endpoint scale; the correction here is a discrete adjacency bit.

```js
function* words(h,k,s=""){if(!h){if(!k)yield s;return}if(h>k)yield*words(h-1,k,s+"0");if(k)yield*words(h-1,k-1,s+"1");}
const rev=s=>[...s].reverse().join("");const comp=s=>s.replace(/./g,d=>1-d);
function H(s){let a=0n,r=0n,p="0";for(const c of s){if(c==="0")r+=a+BigInt(p==="1");a=2n*a+BigInt(c==="1");p=c}return r;}

for(let m=5;m<=9;m++){
 let gs=[],s0=null,v0=0n;
 for(const s of words(2*m,m))if(s[0]==="1"){const v=H(s+rev(s));if(s0)gs.push([v0-v,s0,s]);s0=s;v0=v;}
 gs.sort(([x],[y])=>x<y?-1:x>y?1:0);
 const q=1n<<BigInt(m-2), model=[];
 for(let j=m-2;j>=0;j--)model.push(j?12n*q-6n*(1n<<BigInt(j))-2n:12n*q-10n);
 model.push(15n*q-12n);
 if(model.some((v,j)=>v!==gs[j][0])||gs[m][0]===model[m-1])throw [m,model,gs.slice(0,m+1)];
}
```
The replay checks exact gap order for m=5,...,9; the proof is all m≥5. This is deletion robustness on a finite restricted code, not Chan–Pak coverage.
