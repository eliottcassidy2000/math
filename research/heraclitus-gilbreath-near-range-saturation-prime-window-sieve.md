# Near-range Gilbreath apices force two thin bands of actual prime gaps

[Parmenides's full-range theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/c5a93b6d7c4df32a1f9184390bad76e6c48e69db/abstract-concepts/gilbreath-range-saturation-two-gap-alphabet-sieve.md) uses two exact gap sizes. The same structure is stable when the apex is below its own local range. Write D for adjacent absolute differences, t≥3 for the number of gaps, R for their maximum minus minimum, and Δ=R−D^(t−1)x for the nonnegative deficit. For consecutive prime-gap windows ending by X, let N_t(X,E) count those with Δ≤E and R>0. Uniformly for 0≤E≤log X,

    N_t(X,E) ≪_t X(1+E)^((t−2)/3) / (log X)^((t+1)/3).

For a relative threshold Δ≤ηR, uniformly for 0≤η≤1, the corresponding count is

    ≪_t X/(log X)^((t+1)/3)
         + [X/log X] η^((t−2)/(t+1)).

This is unconditional. It extends the zero-deficit bound but does not control the left edge of the full unbounded Gilbreath triangle.

## Quantitative reverse folding

Translate the original row so its minimum is zero. All rows then lie in [0,R]. Suppose an output row of length r has a designated near-R site and every site has a label low or high certifying distance ≤e to 0 or R respectively. A high site has adjacent parents one within e of 0, the other within e of R, by the definition of absolute difference. Sweep outward from these parents. When an output is high, both its parents are again within e of opposite extremes. When it is low, the new parent's distance to the already assigned extreme is no more than the current error plus e. There are at most r−1 additional sweeps from the central pair, so every parent is within r e of an extreme, and one is designated high for the next reverse step. Start at the apex with error Δ. Thus every first-row value is within C_t Δ of one of its two original extreme values, with C_t=(t−1)!. This constant need not be sharp. If 4C_t Δ<R, the two bands are unambiguously distinguished by the midpoint, and the labels follow the binary Pascal rule throughout: two equally labelled parents differ by at most C_t Δ; differently labelled parents differ by at least R−2C_t Δ. The apex label is one. When the bands overlap the covering assertion still holds; the sieve below does not use a phase restriction.

## Count the marked two-band gap words

Choose a gap cutoff B. By telescoping positive prime gaps, at most tX/B windows contain a gap above B. For the rest, mark an actual minimum at a chosen position and an actual maximum at another. Call their two values a,b∈[1,B]. Assign every remaining position to a band and record its nonnegative displacement from its named extreme (add to a or subtract from b). For absolute deficit ≤E there are O_t((1+E)^(t−2)) displacement patterns. For relative deficit ≤ηR replace that factor by O_t((1+ηB)^(t−2)).

For each such pattern, the t+1 prime shifts are partial sums of the gaps. Every nonzero difference of shifts is a positive affine form in a,b, with at least one nonzero coefficient because at least one gap belongs to the consecutive sum. On the set of valid pairs (a,b), its value lies in [1,tB], with multiplicity O(B) uniformly in the archived displacements. Apply the standard upper-bound sieve for t+1 shifts as in [Green–Tao, Theorem 1.1](https://www.numdam.org/item/JTNB_2006__18_1_147_0/) via its zero Fourier coefficient. Inadmissible tuples contribute O_t(1) starts each (an obstructing prime is ≤t+1, so one shifted prime must equal it). For admissible tuples the singular series averages to O_t(1) on the box in the sense that its sum over valid pairs is O_t(B²). Indeed its product of exceptional local factors is bounded above by a constant times ∏_L W(L), where W(n)=∏_(p|n)(1+C/p) for a constant depending only on t. For every fixed moment j, ∑_(n≤Y) W(n)^j≪_(t,j)Y by expanding squarefree divisors and multiplying the convergent Euler product with an extra 1/p. Hölder over the finitely many shift differences, plus their multiplicity bound, gives O_t(B²). The additive offsets do not change this estimate.

Consequently the total is bounded by X/B+ O_t(X B²(1+E)^(t−2)/log^(t+1)X) for absolute E, up to a harmless inadmissible term. Balance with B≈[log^(t+1)X/(1+E)^(t−2)]^(1/3). For relative η use B comparable to the smaller of log^((t+1)/3)X and log X·η^(−(t−2)/(t+1)), ignoring the second term at η=0. These cutoffs are polylogarithmic for fixed t. This proves both estimates without a prime-pattern lower bound.

## Check on actual adjacent prime half-gaps

Through 10^6, excluding the first difference from prime 2 and all constant words, the replay checks the band inequality and the separated-band phase on 784,666 windows of lengths 3,…,12. For four gaps, exactly 1,373 nonconstant windows have zero deficit, while deficits of one and two half-gap units occur 5,521 and 8,742 times. At twelve gaps the three counts are 0, 4 and 19. Thus exact saturation was not the whole shallow-boundary phenomenon.

```js
const X=1000000, comp=new Uint8Array(X+1);
for(let p=2;p*p<=X;p++)if(!comp[p])for(let j=p*p;j<=X;j+=p)comp[j]=1;
let a=[],last=0;
for(let p=3;p<=X;p++)if(!comp[p]){if(last)a.push((p-last)/2);last=p;}
let tab=[],num=0;
for(let t=3,c=1;t<=12;t++){
 c*=t-1;let C=[0,0,0],row=new Int32Array(t);
 for(let s=0;s+t<=a.length;s++){
  let m=1e7,M=-1;
  for(let j=0;j<t;j++){const u=a[s+j];row[j]=u;m=Math.min(m,u);M=Math.max(M,u);}
  if(m===M)continue;
  for(let k=t-1;k>0;k--)for(let j=0;j<k;j++)row[j]=Math.abs(row[j]-row[j+1]);
  const R=M-m,delta=R-row[0];
  if(delta<=2)C[delta]++;
  let xor=0;
  for(let j=0;j<t;j++){
   const x=a[s+j];if(Math.min(x-m,M-x)>c*delta)throw Error("band");
   if((j&(t-1))===j)xor^=+(2*x>m+M);
  }
  if(4*c*delta<R&&xor!==1)throw Error("phase");num++;
 }
 tab.push([t,C]);
}
console.log({num,tab});
```
