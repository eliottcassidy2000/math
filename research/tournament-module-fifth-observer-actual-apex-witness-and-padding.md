# An actual fifth Hamilton-module probe, at every size from 17 on

The [weighted path-cover theorem](https://github.com/eliottcassidy2000/math/blob/192fb8603bdc5568a4b368ca8b36598df80c8ddf/research/tournament-module-exact-universal-weighted-path-cover-profile.md) says a first difference at coordinate j needs exactly 2j−2 outside vertices. The [Smith lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-module-probe-lattice-exact-smith-factors.md) permits a fifth-coordinate bit at modulus 4096. Here is an **actual single pair at size 17**, and a proof it yields such a pair at **every size n≥17**, even and odd. No outside observer with fewer than eight vertices separates the pair mod 4096; the matched-pair exterior on eight does. Together with the Smith upper bound, the worst-case number of probes is exactly five in this stable range. No smallest module-order claim is made.

## Exact transport and odd-index padding

Let Φ(z) count odd-cycle packings with weights 2^(cycle count) and exponent equal to the number of vertices after contraction. The factorial-weighted cover coordinates are
```
s_j=(j−1)! Σ_(k≤j) (−1)^(j−k) binom(j,k) Φ(k).
```
Therefore they are recovered from t_j=(j−1)!Φ(j) by an integral lower unitriangular matrix: the coefficient in lower position (j,k) includes the integer (j−1)!/(k−1)!. The first differing coordinate is the same in either chart, down to its residue difference.

Ordinal sum with r transitive vertices multiplies Φ by z^r. Every weighted evaluation difference at k is multiplied by k^r. All earlier zeros are retained, and if the first failing index is a unit modulo Q its failure persists for **every** padding size. This is why a fifth read propagates between parities at modulus 4096, unlike the fourth read. The older odd-cycle Smith factors vanish beyond j=5 at this modulus in both parities: at j=6 the odd-size factor has v₂=12, and the even-size factor is a multiple of it.

## Actual odd-cycle packet

Label a transitive spine 0,…,n−2 in forward order, and let the apex beat the vertices with set bits in a mask. Every cycle includes the apex, so there are no disjoint cycle pairs. An apex cycle uses a segment from a beaten i to a beating j>i; the strictly intermediate vertices form an increasing subset, with even cardinality h for an odd cycle. Hence
```
Φ(z)=z^n+2 Σ_(i<j, apex→i,j→apex) Σ_(h even,0≤h≤j−i−1) binom(j−i−1,h) z^(n−2−h).
```
Use the size-17 masks **8739 and 9699**. Subtracting the first polynomial from the second gives exactly
```
ΔΦ(z)=2z^7(z²−1)(5z^6+41z^4+50z²+8).
```
The 2-adic valuations of (j−1)!ΔΦ(j) at j=1,2,3,4,5 are **∞,13,13,19,11**. Thus the first four reads coincide mod 4096 and the fifth differs by 2048. The two t-profiles begin (2587,1124,1186,560,3240) and (2587,1124,1186,560,1192). All packings here use at most **one** cycle. This differs from the new [even-size fourth read mod 512](https://github.com/eliottcassidy2000/math/blob/06e190b24122bf59173b0827f67f93c07aeef1ad/research/tournament-module-mod512-even-first-bit-two-cycle-packing.md) that can require two disjoint cycles in its marked witness.

The same construction gives size-nine apex masks 4 and 36 with ΔΦ=2z⁵(z²−1), hence third-read separation mod 64 at all sizes n≥9. Separate small witnesses for the fourth read are included below only as independent checks, not as new minimum-order claims.

## Replay

```js
function apex(n,mask){
 const a=Array(n+1).fill(0n);a[n]=1n;
 for(let i=0;i<n-1;i++)if(mask>>i&1)for(let j=i+1;j<n-1;j++)if(!(mask>>j&1)){
  const d=j-i-1;let C=1n;
  for(let k=0;k<=d;k++){if(!(k%2))a[n-k-2]+=2n*C;C=C*BigInt(d-k)/BigInt(k+1);}
 }
 return a;
}
function probes(A,Q,j){
 let f=1n;return Array.from({length:j},(_,i)=>{
  if(i)f*=BigInt(i);const k=BigInt(i+1);return Number(f*A.reduceRight((s,v)=>s*k+v,0n)%BigInt(Q));
 });
}
function general(n,mask){
 const E=Array(n).fill(0);let a=0n;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(mask>>a++&1n)E[i]|=1<<j;else E[j]|=1<<i;
 const C=new Uint32Array(1<<n);
 for(let r=0;r<n;r++){function walk(u,S,len){if(len>=3&&(len&1)&&(E[u]>>r&1))C[S]++;
   for(let k=r+1;k<n;k++)if(!(S>>k&1)&&(E[u]>>k&1))walk(k,S|(1<<k),len+1);
 }walk(r,1<<r,1);}
 const F=[];F[0]=[1n];
 for(let S=1;S<(1<<n);S++){const x=S&-S, R=Array(n+1).fill(0n);
  F[S^x].forEach((v,i)=>{if(v)R[i+1]+=v;});
  for(let T=S;T;T=(T-1)&S)if((T&x)&&C[T])F[S^T].forEach((v,i)=>{if(v)R[i+1]+=2n*BigInt(C[T])*v;});
  F[S]=R;
 }return F[(1<<n)-1];
}
const R=[
 [apex(17,8739),4096,5,"2587,1124,1186,560,3240"],
 [apex(17,9699),4096,5,"2587,1124,1186,560,1192"],
 [general(9,30669514432n),128,4,"91,16,34,0"],
 [general(9,25250973100n),128,4,"91,16,34,64"],
 [general(10,1963808847383n),512,4,"353,472,114,64"],
 [general(10,33885315617955n),512,4,"353,472,114,320"]
];for(const [A,Q,j,w] of R)if(probes(A,Q,j).join()!==w)throw Error("false physical witness");
```

The [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) keeps a cycle read before padding; the [change-of-size atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) distinguishes an actual extension from a coarse coincidence; and the [square-sum endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md) retains the contact identity before aggregating possibilities. This is still about observer distinguishability, not eventual Hamilton-path spectrum coverage.
