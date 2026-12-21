# At width thirteen, making 7 active raises the minimum defect from three to five

[Euclid's two-active-prime calculation](https://github.com/eliottcassidy2000/math/blob/eb5dc1e8c63c5d93b7c940c9c72daf8f013ed32a/research/euclid-gilbreath-two-active-primes-cross-wheel-cutoff.md) shows that primes 3 and 5 allow width 13 at defect 3. If the unit-scale slope must be coprime to **all of 3,5,7**, width 13 still occurs at the wheel level, but the minimum is **5**, first at slope **34**. There are exactly twelve marked tapes with root and slope residues counted, eight at defect 5 and four at defect 7. Their displayed least-positive slope representatives all pass the complete prime wheel, not just 3,5,7.

## Fixed-slope width from two prime shadows

Use positions p+2s i+2b_i. For an active prime ℓ, meaning ℓ does not divide s, two different index classes force opposite bits. For a pair of active primes p_1,p_2, the two cross-conflict sites are distinct mod M=p_1 p_2. Their separation is δ mod M, where δ ≡ s^(-1) mod one prime and δ ≡ −s^(-1) mod the other; swapping the sites replaces δ by M−δ. Varying the start simply translates both conflicts by a common residue. Hence at fixed s the exact two-wheel maximum width is max(δ,M−δ)−1. In particular achieving M−2 requires adjacent conflicts, i.e. opposite unit slope signs at the two primes. At width 13 the 3/5 conflict sites must lie immediately outside the observed interval. Enforcing 7 then leaves the following phases.

```
s    root     defect 5    defect 7
11   77       0           2
34   26       2           0
34   101      2           0
71   2        1           1
71   77       1           1
94   26       2           0
```

All residues are mod 105; choose an odd representative of the start. The defect is the number of equal bonds after adjoining endpoint bits 1 and 0, as in the [wheel-defect polynomial](https://github.com/eliottcassidy2000/math/blob/d4e46b179e202a8cc082fad76fc8d28fed1a8b72/research/erdos-gilbreath-wheel-forced-bonds-defect-polynomial.md). The following direct replay enumerates assigned bits, independently of the gap factorization. At slope 34 and start phase 26, tape 0011011010010 is a defect-five witness. Primes larger than 13 cannot have all residues occupied, so checking the 11 and 13 projections of the offsets, besides the specified 3,5,7 phases and odd parity, establishes full wheel admissibility. This is not a proof of prime realization or adjacency.

```js
const primes=[3,5,7], bins={};
for(let s=1;s<105;s++)if(primes.every(p=>s%p))
for(let root=0;root<105;root++){
 function visit(b){
  const i=b.length;
  if(i===13){
   const t=[1,...b,0];
   const q=t.slice(1).filter((v,j)=>v===t[j]).length;
   const key=[s,root,q].join("/");
   bins[key]=(bins[key]||0)+1;
   const a=b.map((v,j)=>2*s*j+2*v);
   if([11,13].some(p=>new Set(a.map(v=>v%p)).size===p))throw Error("later wheel");
   return;
  }
  for(let z=0;z<2;z++)if(primes.every(p=>(root+2*s*i+2*z)%p))visit([...b,z]);
 }
 visit([]);
}
const expected={"11/77/7":2,"34/26/5":2,"34/101/5":2,"71/2/5":1,
 "71/2/7":1,"71/77/5":1,"71/77/7":1,"94/26/5":2};
const sorted=x=>JSON.stringify(Object.entries(x).sort());
if(sorted(bins)!==sorted(expected))throw Error(sorted(bins));
```
