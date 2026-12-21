# Giving away the bit length does not give away the overlap

[Euler's logarithmic mantissa bound](https://github.com/eliottcassidy2000/math/blob/2f32eb04c33391033fe9a9be67c36bc42afba16a/research/euler-chan-pak-overlap-mantissa-exact-and-logarithmic.md) counts the full report, including length. Here is a conditional counting bound in the [three-party two-public-vertex strong collar](https://github.com/eliottcassidy2000/math/commit/2f29c53764a45bc435e03a66b16225aae649fda0), where the reader is told the binary length L for free. On a fixed length one still needs logarithmically many bits to recover the overlap, and the largest histogram fibre has order m³. This holds for arbitrary reports, not only leading or trailing digits.

The gate types (h,f) are (17,224), (23,272), (29,320), (33,360), (37,376); the strong count is the sum of the two products. The overlap is the number of (23,272) gates. Let L0 be the length of 23^m+272^m.

**A single length carries every overlap.** Fix b overlap gates. Initially put the remaining m−b gates at type (17,224); then change them one at a time to (37,376). The count endpoints bracket 23^m+272^m. For one change the count ratio is a convex combination of 37/17 and 376/224=47/28, with weight h/(h+f) at 37/17. Every gate has h/f≤37/224, so that weight is <1/6 for m≥1. The ratio therefore lies in [47/28,2), and the walk cannot skip a binary length. Every b from 0 to m occurs at L0. Hence any fixed-width or prefix-free report of the exact overlap, conditional on free length, needs at least ceil(log₂(m+1)) worst-case bits. For overlap modulo ℓ the corresponding lower bound is ceil(log₂ min(ℓ,m+1)).

**Histogram fibres grow cubically.** Fix b gates of type 23, c of type 29 and d of type 33, with c+d≤floor((m−b)/3). The same walk among the remaining gates still brackets the reference. For the low endpoint use 33·17²<23³ and 360·224²<272³, and for the high endpoint all types used are at least the reference type componentwise. Thus the L0 fibre contains at least
```
sum_{b=0}^m binom(floor((m−b)/3)+2,2) = m³/54 + O(m²)
```
different histograms. Conversely once b,c,d are fixed, two changes of the remaining type multiply the sum by at least (47/28)²>2. At most two histograms per triple fit in any binary length, so every length has at most 2 binom(m+3,3) histograms. The information-theoretically optimal unrestricted fixed-width report given length is therefore 3 log₂ m+O(1) bits for the full histogram (index within the length) and exactly ceil(log₂(m+1)) for overlap (report the overlap). Neither conclusion gives a cheap way for parties to compute that report.

At 65 gates the reference length is 526 and includes all 66 overlaps and 15,844 histograms; the largest length fibre is 43,904 at length 539, so a histogram index needs exactly 16 bits given length. Prefix-only decoding at this width was priced at 21 bits by Euler. The gap is between arbitrary coding and a specified mantissa measurement.

```js
function profile(m) {
 const A=[17n,23n,29n,33n,37n], F=[224n,272n,320n,360n,376n], pow=B=>B.map(b=>Array.from({length:m+1},(_,i)=>b**BigInt(i))),p=pow(A),q=pow(F);
 const home=(23n**BigInt(m)+272n**BigInt(m)).toString(2).length,L=new Map;
 for(let a=0;a<=m;a++)for(let b=0;b<=m-a;b++)for(let c=0;c<=m-a-b;c++)for(let d=0;d<=m-a-b-c;d++){
 const e=m-a-b-c-d,H=p[0][a]*p[1][b]*p[2][c]*p[3][d]*p[4][e]+q[0][a]*q[1][b]*q[2][c]*q[3][d]*q[4][e];
 const l=H.toString(2).length,o=L.get(l)??{count:0,mask:0n};o.count++;o.mask|=1n<<BigInt(b);L.set(l,o);
 }const at=L.get(home),size=at.mask.toString(2).replaceAll("0","").length,peak=[...L].reduce((a,b)=>b[1].count>a[1].count?b:a);
 if(size!==m+1)throw Error("full overlap");
 return [m,home,at.count,peak[0],peak[1].count,Math.ceil(Math.log2(at.count)),Math.ceil(Math.log2(peak[1].count))];
}
console.log([1,4,8,16,26,32,48,65].map(profile));
```
