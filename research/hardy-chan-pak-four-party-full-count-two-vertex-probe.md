# Four private parties: exact count, one probe, two extra vertices eventually

[Kaczynski's four-private-arc gate](https://github.com/eliottcassidy2000/math/blob/f4d88bd50756c86f50e33903c1c7efe2da52dda7/research/chan-pak-four-party-six-vertex-intersection-gate-and-communication.md) gives intersection parity. In fact the exact product h of its Hamilton path counts gives the entire intersection size:

    k = (v3(h) − v11(h))/3.

The all-ones input gives h_i=27; 33 is the only other gate count divisible by 3 and the only one divisible by 11, so its contribution cancels. The remaining counts are 29 and 37. No integer factorization algorithm is needed: the decoder repeatedly divides by two fixed small primes.

## Why a single +2-vertex probe eventually suffices

For each gate let f_i count its ordered two-path covers including empty slots. Subset DP gives the following distinct joint settings:

    (h_i,f_i) = (27,288), (37,352), (29,320), (33,336), (37,376), (33,360).

The count f_i is verified by summing h_i(S)h_i(complement S) over all vertex subsets, taking h_i(empty)=1. Both registers multiply under the one-way order join of m gates. For A the resulting core, add singleton vertices b,c and orient A→b→c→A. The host is strong and has count **H=f+h**, by the [three-block wrapper formula](https://github.com/eliottcassidy2000/math/blob/32c862403c9fa90df3ed6915a6600d9263d7eeba/research/hardy-chan-pak-one-strong-full-overlap-probe.md) with F1(C)=1, F2(C)=2.

For two distinct possible f values all prime factors are in the fixed set {2,3,5,7,11,47}, with exponents O(m). The nonzero logarithm of their ratio is a linear form in the logs of those six fixed primes. [Matveev's lower bound](https://doi.org/10.1070/IM2000v064n06ABEH000314) gives |log(f₁/f₂)| ≥ c m^(−K) for absolute effective constants c>0,K. If f₂>f₁, then f₂−f₁ ≥ f₁ log(f₂/f₁), and f₁≥288^m. For all sufficiently large m, that separation exceeds 37^m, while 0<h≤37^m. Thus the intervals [f,f+37^m] for distinct f do not overlap. Read H once, locate the possible f interval containing it, and subtract. Identical f values do not need separating. The finite alphabet permits enumeration of all products f by six multiplicities, not by all private inputs.

This gives **one strong (6m+2)-vertex tournament** for all sufficiently large m. An absolute threshold exists effectively; it is not claimed to be small. For any m the CRT fallback works since 8^m divides f: choose the transitive public C in the cited single-probe method so its CRT modulus exceeds the h-range. In particular one strong probe of size 6m+O(1) suffices uniformly in m, using the +2 wrapper eventually. For the literal +2 wrapper, a separate exact computation verifies m=1,…,23: 475,019 multiplicity profiles and no collision with differing h (indeed all H values are distinct at each of those m). No gap between the finite verification and the effective eventual range is swept away.

```js
const P=[[27,288],[37,352],[29,320],[33,336],[37,376],[33,360]];
let checks=0;
for(let m=1;m<=23;m++){
 const seen=new Map();
 const V=P.map(([h,f])=>Array.from({length:m+1},(_,k)=>[BigInt(h)**BigInt(k),BigInt(f)**BigInt(k)]));
 function go(i,n,h,f){
  if(i===5){
   h*=V[i][n][0];f*=V[i][n][1];const H=h+f;
   if(seen.has(H))throw Error("collision at "+m);
   seen.set(H,h);checks++;return;
  }
  for(let k=0;k<=n;k++)go(i+1,n-k,h*V[i][k][0],f*V[i][k][1]);
 }
 go(0,m,1n,1n);
}
if(checks!==475019)throw Error("profile count");
```

## Ordered board, not unrestricted communication

The exact-count output also has a precise ordered public price. Put d₀(s)=ceil(log₂(s+1)) and d_{j+1}(a)=ceil(log₂ Σ_s binom(a,s)2^d_j(s)). Then d₃(m) is the cost; the last sender has s+1 possible outputs, and each prior sender must distinguish the surviving intersections inside its current set. Kraft applies at each stage as in [Littlewood's three-party proof](https://github.com/eliottcassidy2000/math/blob/91898334af5d3aab63716f575f1b097afd8512f1/research/littlewood-chan-pak-three-party-exact-count-kraft-and-strong-probes.md). Dropping the roundings gives 4^m(1+m/4) for the outer weight, and all roundings together change the logarithm by O(1). So the exact public output costs 2m+log₂m+O(1), versus 2m+2 for parity; at m=5 the comparison is 13 versus 12. With only the final party needing the output, both cost 2m+1.

This is a fixed-alphabet measurement theorem, not a prescribed-count construction for Chan–Pak and not a general lower bound for all interactive protocols.
