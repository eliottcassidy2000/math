# The trace aliases reverse at prime 67, but only before conditioning on the endpoints

For the two equal-wall, equal-multiset collars A=1212221 and B=1222121 (the digits represent steps 6 and 12 after the marked 4), take a uniform CRT phase with start fixed to 1 mod 6. A success means every named endpoint survives the chosen prime cutoff and every omitted hole is hit by at least one prime through that cutoff. This is a finite wheel density, not a frequency of actual prime blocks.

* In the full phase space A has greater success density at cutoffs 31 through 61. At prime **67** B first moves ahead, and stays ahead at every larger prime cutoff.
* If we condition on the named endpoints surviving at that same cutoff, A has strictly greater full-cover probability at **every** cutoff from 31 onward.
* More strongly, conditional on endpoint survival, A has stochastically fewer remaining holes at every such cutoff.

This compares the two *individual* aliases. It differs from the [density reversal between two certificates for the joined 192-spacing pattern](https://github.com/eliottcassidy2000/math/blob/bee270b9b5e8c7bff2f163edbe219972a7da00ce/research/gilbreath-composite-cover-optimal-phases-and-conditioned-density-reversal.md) and from the [minimum modulus with redundancy](https://github.com/eliottcassidy2000/math/blob/a3dc3d6f93fdd79461b5adf8d510cc7ffa7c2c75/research/gilbreath-robust-composite-cover-primorial-laws-for-trace-aliases.md). The [original actual collared blocks](https://github.com/eliottcassidy2000/math/blob/e3e484e3954d5194261604d2853b4167f985d13a/research/gilbreath-six-twelve-prime-collars-billion-and-trace-alias.md) establish the trace alias, not this CRT law.

## The exact sufficient state becomes a count

Both patterns span 70, contain nine endpoints and have fifteen even holes not already covered by the mod-6 phase. Through prime 31 retain the actual mask, as in the [residue-tree register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md). For p>35 all offsets are distinct mod p: they are even, and a nonzero repeated offset difference would be at least 2p. Therefore for a phase with h uncovered holes, p has exactly h allowed residues hitting one hole and p−9−h allowed residues hitting none. The first tail prime after 31 is 37, so no intervening step needs a different rule.

If N_h counts endpoint-preserving phases with h holes still uncovered, update exactly by
```
N'_h = (p−9−h)N_h+(h+1)N_(h+1).
```
At 31 the two rows, indexed by h=0,...,8 (higher entries zero), are
```
A: 230 20410 366664 2294144 6003654 6920394 3429604 647780 29120
B: 215 19748 360763 2301339 6395588 8432481 5076902 1133184 39780
```
For unconditioned density the denominator is the same. The row difference has a positive prefix and negative suffix; the positive triangular update cannot create a second sign change or turn an all-negative row positive. Direct propagation through 61 gives N_0(A)=2994649162409446 and N_0(B)=2983634329100048. At 67 they are 220961249989739782 and 221024823251938346. Every entry of the difference row is then negative, proving permanence.

For conditional probabilities normalize each row by its sum (19712000 for A and 23760000 for B at 31). At each h=0,...,7 the cumulative probability for A is strictly greater by exact rational comparison. Subsequent steps divide the update by p−9. They preserve stochastic order: use the same uniform choice for both ordered counts, decreasing a count h just when the draw is ≤h/(p−9). A larger count can decrease alone, but cannot become smaller. Strictness at zero persists: the chance of eventual full cover from h=0 is one and from h=1 is strictly below one at every finite cutoff.

## Replay
```js
const P=[5,7,11,13,17,19,23,29,31];
function small(w){
 const E=[0,4];for(const x of w)E.push(E.at(-1)+6*Number(x));
 const H=Array.from({length:35},(_,i)=>2*i+2).filter(x=>!E.includes(x)&&x%3!==2);
 let S=new Map([[0,1n]]);
 for(const p of P){
  const T=new Map;
  for(let r=0;r<p;r++){
   if(E.some(x=>x%p===r))continue;
   const s=H.reduce((a,x,i)=>a|(x%p===r?1<<i:0),0);
   for(const [m,k] of S)T.set(m|s,(T.get(m|s)??0n)+k);
  }
  S=T;
 }
 const R=Array(16).fill(0n);
 for(const [m,k] of S){let h=15;for(let x=m;x;x&=x-1)h--;R[h]+=k;}
 return R;
}
let A=small("1212221"),B=small("1222121");
const sa=A.reduce((a,b)=>a+b),sb=B.reduce((a,b)=>a+b);
let a=0n,b=0n;
for(let i=0;i<8;i++){a+=A[i];b+=B[i];if(a*sb<=b*sa)throw Error("dominance");}
if(A[0]!==230n||B[0]!==215n)throw Error("base");
for(const p of [37,41,43,47,53,59,61,67]){
 const step=X=>X.map((v,i)=>v*BigInt(p-9-i)+(X[i+1]??0n)*BigInt(i+1));
 A=step(A);B=step(B);
 if((A[0]>B[0])!==(p<67))throw Error("crossover");
}
if(A.some((v,i)=>v>B[i])||A[0]===B[0])throw Error("permanence");
```

The change of ranking is about conditional versus unconditioned CRT phase density. Neither density forces endpoints to be prime or settles the wall starting at 2.
