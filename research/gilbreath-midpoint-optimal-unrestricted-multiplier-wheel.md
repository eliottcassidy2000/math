# Fifteen symmetric midpoint pairs per 210 multipliers is sharp

Keep the two long phases (at least seven equal-offset marks) of the [exact cap-18 Gilbreath packet](https://github.com/eliottcassidy2000/math/blob/69fc54ed04492a03155ebffdc4704b4a9e2099bf/research/gilbreath-exact-00100-cap-eighteen-prime-admissible-lift.md) and the [symmetric bracket probes](https://github.com/eliottcassidy2000/math/blob/3bf7fab7404087f5629ed19ac3152ab0f3cc935d/research/ramanujan_gilbreath_exact_midpoint_symmetric_brackets_210.md). All marked endpoints and both sides of each selected probe pair should be prime, each true midpoint composite. Use one secondary spacing B for the whole packet. The positive integer multipliers k in the distances kB need not form an arithmetic progression, and each gap may choose its own set of r distinct k.

**Exact:** write r=15q+i with 1≤i≤15. The least possible common cap on k in either long phase is W(r)=210q+w_i, where
```
i:    1   2   3   4   5   6   7    8    9   10   11   12   13   14   15
w_i:  9  21  36  51  63  75  93  105  117  135  141  165  177  189  201
```
Thus four pairs fit within 51B, whereas a four-term arithmetic progression with the sharp step 210 already spans 630B. The optimal mean cap for freely chosen multipliers is 14 per pair, not 210. These caps simultaneously apply to all gaps; they are not claims about prime magnitudes or consecutive marks.

## Exact wheel and lifting

Write the marked endpoints as x+2jA+C_j and midpoint as x+(2j+1)A+c_j. At p=3,5,7 the long flat run forces A=0 mod p. At p=2 only A parity matters; x is odd. The allowed x at the odd primes is 1 mod 3, 4 mod 5, and one of {2,5} mod 7 in phase 0 or {2,5,6} in phase 4. B is a unit at all four primes: if B vanished modulo p then the union of the marked and midpoint residues hits every class (at p=2 both midpoint parities occur regardless of A). For a fixed choice of A mod 2 and x mod 7, and a shared unit B mod 210, each gap's list of legal positive k is periodic mod 210. Its residues are exactly the ones avoiding both signs of the forbiddance x+(2j+1)A+c_j modulo each of the four primes.

There are at least 15 legal residues per gap in every setup, because the numbers of choices are at least 1,1,3,5 at 2,3,5,7. In a flat gap c_j=70 the odd-prime forbidden value is nonzero (the same C_j=70 occurs at marked endpoints), so all three odd bounds are attained: there are exactly 15 residues. For the lower bound it suffices to take the maximum of the i-th legal multiplier just among the gaps with exactly 15 residues; after q blocks that maximum increases by precisely 210q in every setup. For the upper bound take the maximum among all gaps; if all have i choices by w_i in one setup, each has another 15q by 210q+w_i. The finite replay shows both extremizations give the identical w_i on both phases.

The larger primes introduce no further restriction for the construction: take A=B=0 and let x avoid the negative marked and midpoint constants, which miss a residue at each p≥11 (the replay checks the small possibilities). CRT combines these with the four small-prime conditions. As in the symmetric-bracket source, any fixed finite set of composite midpoint requirements can be installed on fresh auxiliary primes without blocking any marked prime form. The desired prime forms have nonproportional linear parts, indexed by their distinct A and signed B coefficients. Apply [Green–Tao](https://annals.math.princeton.edu/2010/171-3/p08) and [Green–Tao–Ziegler](https://arxiv.org/abs/1009.3998) in boxes with B/A arbitrarily small, in the prescribed CRT classes. The paired probes then lie inside each gap, with distance o(gap) along a sequence. No statement is made about unmarked integers elsewhere in those gaps.

## Exact replay

```js
const phases=[
 [0,0,4,18,34,34, ...Array(7).fill(70),102,130,150,174,190],
 [0,4,4,18,34,34, ...Array(7).fill(70),102,130,150,174,174]
];
const P=[2,3,5,7],mod=(a,p)=>(a%p+p)%p,I=n=>Array.from({length:n},(_,i)=>i);
const target=[9,21,36,51,63,75,93,105,117,135,141,165,177,189,201];
for(const C of phases){
 const H=[...new Set(C.slice(1).map((c,i)=>(c+C[i])/2))];
 const opt=P.map(p=>I(p).filter(x=>C.every(c=>mod(x+c,p)!==0)));
 if(opt.slice(0,3).map(x=>x.join()).join()!=='1,1,4')throw Error('phases');
 for(const p of [3,5,7])
   if(new Set([...C,...H].map(c=>mod(c,p))).size!==p)throw Error('zero drift');
 if(new Set(H.map(c=>c%2)).size!==2)throw Error('parity drift');
 for(const p of [11,13,17,19])
   if(new Set([...C,...H].map(c=>mod(c,p))).size===p)throw Error('extra wheel');
 if(new Set([...C,...H]).size>22)throw Error('higher primes');
 let lo=Array(15).fill(211),hi=lo.slice();
 for(const A of [0,1])for(const x7 of opt[3])for(const B of I(210).filter(b=>P.every(p=>b%p))){
  const X=[1+A,1,4,x7];
  const K=H.map(c=>I(210).map(i=>i+1).filter(k=>P.every((p,j)=>
    mod(X[j]+c+k*B,p)!==0&&mod(X[j]+c-k*B,p)!==0)));
  if(K.some(L=>L.length<15)||K[H.indexOf(70)].length!==15)throw Error('count');
  for(let i=0;i<15;i++){
   lo[i]=Math.min(lo[i],Math.max(...K.filter(L=>L.length===15).map(L=>L[i])));
   hi[i]=Math.min(hi[i],Math.max(...K.map(L=>L[i])));
  }
 }
 if(lo.join()!==target.join()||hi.join()!==target.join())throw Error([lo,hi]);
}
```
