# The sharp-width torsion tent has two exact eventual scale slopes

Use the [all-scale admissibility census](https://github.com/eliottcassidy2000/math/blob/173887dae8742b45813cc5c68f849f4e273dc859/research/gilbreath-mod-five-sharp-width-all-scales-span.md). At each positive scale s let F(s) be the minimum admissible span for the width-thirteen mod-five tent. For all s>=195195 the exact formula is
```
F(s) = 62s + 26m_87(s)       if 3 does not divide s;
F(s) = 50s + 26m_155(s)      if 3 divides s.
```
Here m_w(s) is the least positive integer obeying the wheel rules below. It is a function of s mod 15015. The eventual leading slopes are sharp: on each of the 15015 scale residues, these formulas give an exact affine function, not just a bound. No consecutive-prime occurrence is asserted.

The minimizing translated half-gap profiles z are
```
w=87:  0,0,1,3,6,2,7,2,6,3,1,0,0    (sum 31)
w=155: 0,0,1,3,0,4,9,4,0,3,1,0,0    (sum 25).
```
The actual half-gaps are m+s z. At a prime p dividing s, require m=0 mod p. At p not dividing s, the allowed residues of m/s are:
```
p         3          5          7               11,13
w=87      {0}        {0,2}      {1,4,5,6}       all
w=155     empty      {2,3,4}    {0,1,2,3,4,6}   all
```
Thus at each scale in the claimed regime its selected template has at least one class by CRT and m_w(s)<=15015.

## Exact finite part and cutoff

The ten signed nonzero increments of the sharp-width tent give 1024 templates. Translate each to minimum zero and sum the entries. Use the unit-wheel masks to filter on primes not dividing s; primes dividing s are always satisfiable individually by m=0. The following replay gives the unique minimum-sum word in each of the three wheel regimes of the source census. There are no other smaller-sum shapes.
```js
const inc=[0,1,2,3,4,5,5,4,3,2,1,0], ps=[3,5,7,11,13];
const good=(z,p,m)=>{
  let t=0,bits=1;
  for(const v of z){t=(t+2*(m+v))%p;bits|=1<<t;}
  return bits!==(1<<p)-1;
};
const best=[Infinity,Infinity,Infinity], words=[[],[],[]];
for(let w=0;w<1024;w++){
  let z=[0],i=0;
  for(const t of inc) z.push(z.at(-1)+(t ? ((w>>i++&1)?t:-t) : 0));
  const mn=Math.min(...z);z=z.map(v=>v-mn);const T=z.reduce((a,b)=>a+b,0);
  const wheel=ps.map(p=>Array.from({length:p},(_,m)=>good(z,p,m)).some(Boolean));
  for(let j=0;j<3;j++)if(wheel.slice(j).every(Boolean)){
    if(T<best[j]){best[j]=T;words[j]=[];}
    if(T===best[j])words[j].push(w);
  }
}
if(String(best)!=="31,25,25"||JSON.stringify(words)!=="[[87],[155],[155]]")throw Error("bad certificate");
```
The total span is 2sT+26m. Any competing shape has T at least one higher, and can save at most 26(15015-1) by lowering m. For s>=13*15015 the saving cannot offset even one unit of T. The cutoff here is sufficient, not claimed minimal. The finite unit-scale minimum 202 concerns the opposite regime and is unaffected.

## Full exceptional-scale ledger

The eventual templates are uniquely optimal at every positive scale except the following 50 values:
```
1, 5, 7, 9, 11, 13, 14, 18, 19, 21, 25, 33, 45, 55, 65, 77, 91, 99, 112, 117, 121, 143, 154, 182, 198, 209, 231, 234, 247, 273, 275, 325, 429, 495, 585, 715, 847, 1001, 1232, 1287, 1456, 1573, 2002, 2574, 2717, 3003, 3575, 6435, 11011, 16016
```
The last exception is s=16016, where word 812 reaches 1,295,294 instead of 1,305,304. Thus 16,017 is the *sharp* cutoff for universal agreement with the two-template law. There are no ties with an eventual template outside these exceptions.

To extend the replay, store each word's sum T and mask table good(z*s,p,m) for s,m from 0 to p-1. Loop s=1,...,195194. Compute m0 for the reigning word by reading residues from 1 through 15015; if s>13(m0-1), the earlier difference bound rules out even a tied competitor. In the remaining 812 cases, put u equal to the product of primes in {3,5,7,11,13} dividing s. For every other word with a nonempty wheel, try m=u,2u,... as long as 13m+sT <= 13m0+sT0 (or stop earlier at the best current total). The first m in that progression passing every local mask is its least possible m; keep the lowest total. The masks test directly whether the offset set misses at least one residue. The numerical search involves only a fixed finite range; the preceding exact bound closes every subsequent scale.