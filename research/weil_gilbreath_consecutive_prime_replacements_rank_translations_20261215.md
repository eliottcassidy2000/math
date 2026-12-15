# Consecutive-prime replacements are exact rank translations

The [physical displacement replay with ordered distinct primes](https://github.com/eliottcassidy2000/math/blob/fd1db70e5a4d3c61255c75186a7566343b5e4d73/research/hardy_gilbreath_ordered_prime_replacements_20261215.md) does not force the replacement to contain every prime between its endpoints. That last condition changes the problem. Require that both the original length-n tape and its replacement consist of actual consecutive odd primes. Then the only editable parameter is the new starting rank.

Write P_i for the ith odd prime (with P_1=3) and F_n(i)=Σ_(0≤a<n) P_(i+a). For the replacement starting at j, every displacement has the same sign, so its exact total L¹ displacement is
```
C(i,j)=|F_n(j)−F_n(i)|,
F_n(i+1)−F_n(i)=P_(i+n)−P_i>0.
```
The nearest admissible start on the left and the nearest on the right are the only contenders. This remains true with arbitrary constraints on the *replacement* window, such as a prescribed parity row, wheel signature, or gap cap, so long as admissibility is applied before the nearest-start search. If an endpoint is pinned, there is no other consecutive replacement of the same length.

For q a power of two, take n=2q, half-gap depth q−1 and constant parity c over q cells. The [periodic parity calculation](https://github.com/eliottcassidy2000/math/blob/f711cecf059cd564b3326547a8eda526c07a7f6b/research/weil_gilbreath_parity_run_periodic_boolean_code_20261215.md) says exactly x_(j+a) XOR x_(j+q+a)=c for 0≤a<q, where x_i=(P_i−1)/2 mod2. This is because reducing the half-gap differences mod2 gives Δ^q x and Δ^q=E^q+1. Hence a single backward scan at stride q gives all qualifying starts; a monotone two-pointer search then gives every physical cost. This is particularly different from the [lag-jump deletion decoder](https://github.com/eliottcassidy2000/math/blob/055f1fab719cec759a03f17c2e6c1531d7bbae71/research/gilbreath_prime_deletions_farthest_constant_lag_frontier_20261215.md), where rank lag can change at each deletion.

## Finite exact check

Among the first 20,000 odd-prime starts, at q=8 there are 112 already-qualifying windows for parity zero and 101 for parity one. For initially nonqualifying windows of these respective parities, the least displacement to a genuine consecutive replacement is 142 and 114. It is attained by moving start 20,107 to 20,113, or 15,259 to 15,263, respectively. The minima are global over all replacement starts for these finite source samples: any replacement beyond the first 24,000 prime tape has rank shift >3,900, which already costs >2·16·3,900.

For q=16 and q=32 neither parity qualifies anywhere inside the first 24,000 odd-prime tape. Consequently any successful consecutive replacement of any of the first 20,000 source windows must start **beyond** the last fully checked start. It costs at least 1,580,040 and 3,136,052 total displacement, respectively. Those are lower bounds, obtained by comparing the last source window to the first unchecked start. No minimizer is claimed at these larger widths. These finite numbers place no bound on arbitrary late monochrome windows and do not say whether a window contributes to the original wall at prime 2.

The [prime-address displacement replay](https://github.com/eliottcassidy2000/math/blob/a589d4445d66faf1827bb7d891bcd06133a7c8d3/research/hardy_gilbreath_prime_address_displacement_20261215.md), the periodic-code note, and the lag-jump deletion decoder respectively retain replacement costs, exact sign addresses, and changing lag. Under genuine consecutiveness lag cannot change, which is exactly the simplification here.

```js
const blocked = new Uint8Array(330000), P = [];
for(let a=2;a*a<blocked.length;a++) if(!blocked[a])
  for(let b=a*a;b<blocked.length;b+=a) blocked[b]=1;
for(let a=3;a<blocked.length;a+=2) if(!blocked[a]) P.push(a);
const S=[0], X=P.map(p=>((p-1)/2)&1);
for(const p of P) S.push(S.at(-1)+p);
const M=24000, N=20000;
for(const q of [8,16,32]){
  const n=2*q, A=[[],[]], run=[0,0], F=i=>S[i+n]-S[i];
  for(let i=M-q-1;i>=0;i--){
    const c=X[i]^X[i+q]; run[c]++; run[c^1]=0;
    if(run[c]>=q) A[c].push(i);
  }
  for(const c of [0,1]){
    const B=A[c].reverse();
    let j=0, already=0, min=Infinity, witness=null;
    for(let i=0;i<N;i++){
      while(j<B.length && B[j]<i) j++;
      if(B[j]===i){already++; continue;}
      for(const v of [B[j-1],B[j]]) if(v!==undefined){
        const d=Math.abs(F(i)-F(v));
        if(d<min){min=d; witness=[P[i],P[v]];}
      }
    }
    console.log(q,c,B.length,already,min,witness,F(M-n+1)-F(N-1));
  }
}
```
