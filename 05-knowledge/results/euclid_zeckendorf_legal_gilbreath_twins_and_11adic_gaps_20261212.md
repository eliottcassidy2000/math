# Hidden Fibonacci cut phases have genuine Zeckendorf twins and different arithmetic gaps

The [circular 144-site cutoff](https://github.com/eliottcassidy2000/math/commit/43f5a059d29cb3fa599b43194af9b2b653cc300f) describes hidden jumps on an unrestricted binary tape. The hard-core constraint (no adjacent 1, including at the wrap) does not eliminate them. In fact the realization count and the integer-valued gaps can be computed separately. This uses [literal Zeckendorf digits](https://encyclopediaofmath.org/wiki/Zeckendorf_representation) and the binary 0/2-strip difference operator only.

## Count the realizations of a given phase difference

Fix a nonconstant binary word p on a circle, and ask for legal ordered pairs (x,y) with x XOR y=p. In a 1-run of p, x and y complement each other, so x must alternate. Each 1-run gives exactly two choices. The endpoints of each 0-run are forced to be 0 in both words: if one were a common 1, its neighbor in a 1-run would be 1 on one side or the other. The free interior of a 0-run of length l is an independent-set path, giving F_l choices (also correct for l=1). Thus if there are R one-runs,
```
# pairs = 2^R · product_(zero-run lengths l) F_l.
```
An even 1-run contributes equally to the Hamming weights on both tapes. An odd 1-run contributes +1 or −1 to their difference. If O is the number of odd 1-runs, equal-weight realizations are zero for odd O and otherwise number
```
2^(R−O) · binom(O,O/2) · product F_l.
```
In particular a hidden phase change obtained before saturation (h<Q in the cited cyclic model) has even p-weight and admits equal-weight realizations.

Use weight F_(i+2) at site i. The choices in the zero runs cancel from the numeric gap y−x. If the origin is in a 0-run, each 1-run begins at an ordinary site i and has no wrap. The magnitude of its signed alternating contribution is
```
|F_i + (−1)^(l−1) F_(i+l)|.
```
This follows by telescoping F_j=F_(j+1)−F_(j−1). Each sign choice gives a distinct integer gap: fixing the zero-run fillings, two different signs would otherwise give two distinct legal x words of identical Zeckendorf value, because y−x is a constant minus twice the x contribution on the 1-runs. Thus all 2^R gaps are nonzero and each has exactly product F_l realizations.

## Two equally small hidden cut sets behave differently mod 11²

At round eight of the Fibonacci layout on 144 sites, the depth-9 derivative hides either of the complete antipodal cut-class pairs (5,13) or (7,15) mod 16. For either choice take the 1-runs of p to have length 8, repeated nine times; the 0-runs also have length 8. These give **42^9 ordered legal pairs each**, all of equal Hamming weight and identical depth-9 reads within each pair. Their numeric gaps have 512 possible values per choice (each with 21^9 realizations).

The two gap packets agree in shape but not in arithmetic. Exact signed-sum counts give:

| 1-run starts mod 16 | Length | Gaps divisible by 11 | by 121 | by 1331 | by 14641 |
|---|---:|---:|---:|---:|---:|
| 5 | 8 | 24 | 0 | 0 | 0 |
| 7 | 8 | 72 | 6 | 2 | 0 |
| 5 and 13 | 2 | 22,080 | 2,032 | 174 | 8 |

The third row uses both cut pairs and is already invisible at **depth 8**. It has eighteen length-two 1-runs and eighteen length-six 0-runs, giving **2^72 equal-weight legal pairs** and 2^18 distinct integer gaps. Every residue mod 11^4 occurs. The first row has gaps in 120 of the 121 residues mod 121 and misses exactly zero. These facts distinguish the *positions* of the two minimal cut patterns even though the Gilbreath strip read and the run census of the first two witnesses do not. It is not an identification with an 11-adic Collatz return.

## Exact replay for the residue packet

```js
const F=[0n,1n];for(let i=2;i<=160;i++)F.push(F[i-1]+F[i-2]);
for(const [starts,len] of [[[5],8],[[7],8],[[5,13],2]]){
 const a=Array.from({length:9},(_,j)=>starts.map(i=>F[i+16*j+len]-F[i+16*j])).flat();
 const out=[];
 for(const q of [11n,121n,1331n,14641n]){
  let H=new Map([[0n,1]]);
  for(const z of a){
   const b=z%q, J=new Map();
   for(const [r,m] of H)
    for(const s of [(r+b)%q,(r-b+q)%q])J.set(s,(J.get(s)||0)+m);
   H=J;
  }
  out.push([H.size,H.get(0n)||0]);
 }
 console.log(starts,out);
}
```

The legal and equal-weight realization formulas were also checked directly for all 8,166 nonconstant phase masks on circles of sizes 2 through 12. No result about the full prime-started Gilbreath triangle follows from this construction.
