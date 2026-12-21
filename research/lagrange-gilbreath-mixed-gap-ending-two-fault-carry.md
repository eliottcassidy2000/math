# One wrong gap and one wrong ending: a carry-split Pascal scan

**PROVED** for signed and punctured binary Pascal banks. This extends [the same-source two-fault scan](https://github.com/eliottcassidy2000/abstract-structures/blob/d7d34eccc0b6e12834156badf71d4b3011561202/abstract-concepts/gilbreath-two-raw-faults-superset-max-transform.md), which explicitly leaves the shifted mixed masks open. The problem is a numerical error model for a Gilbreath arithmetic replay. It does not give a new prime-panel cutoff or establish a cap/reset. The [older Gold32 overlap record](https://github.com/eliottcassidy2000/math/blob/03e5684d45c69867ab28738b3c9d6b5d6ebcbba1/research/cauchy-elliptic-gold32-exact-bridge-erasure-distortion.md) is an archive analogy: provenance of the overlap matters more than the two separate counts.

At tested row r set w(r)=2e_r−1; use weight zero outside the test. A wrong raw gap at u flips rows r containing u as a binary subset. Let Z(j)=sum of w(r) for r containing j. For an ending at v>0 the row r+1 incidence is the XOR of the row-r columns v and v−1 by Pascal. Its loss alone is E(v)=Z(v)+Z(v−1)−2Z(v OR (v−1)). For v=0, E(0)=Z(0). The mixed loss is
```
Z(u)+E(v)−2[Z(u OR v)+Z(u OR (v−1))−2Z(u OR v OR (v−1))].
```
The overlap is signed, not its cardinality; zeros may refund ones. At v=0 it instead reduces to Z(0)−Z(u), including the cancellation u=0.

## Carry decomposition

Fix c=v₂(v), b=2^c, L=2b and write u=LU+l (0≤l<L), v=LV+b, v−1=LV+b−1. Set T=U OR V. The bracket in the mixed loss becomes
```
Z(LT+(l OR b)) + Z(LT+(l OR (b−1))) − 2Z(LT+L−1).
```
All three overlaps now depend on T and l, **not** on how the high bits T split between the two faults. For each c,T, do a max upper-zeta transform of E(LV+b) over allowed V contained in T. For each U contained in T, use the lookup at T XOR U, which enforces U OR V=T. Scan l for the allowed gap reports. It is legal to let U=V: gap and ending reports are different physical kinds. One-error or zero-error cases can be added by the direct maxima of Z, E, and 0. To save a mixed-fault witness, store an attaining V alongside the max transform.

For N=2^k, summing over T at fixed c costs O((k−c−1+2^(c+1))3^(k−c−1)). The geometric sum over c is O(k3^k)=O((log N)N^log₂3), and reusable storage is O(N). The array initialized for a given T is touched only on its submasks. This is exact also for differently punctured gap and ending banks. It assumes arbitrary corruptions of the two source reads, not two independent *driver output* flips.

## Replay

252 independently generated signed and punctured banks (including allowed v=0) agree with direct evaluation of row-r and row-(r+1) masks.
```js
console.log((()=> {
function mixed(W,A,B){
 const N=W.length,k=Math.log2(N),Z=Float64Array.from(W);
 for(let z=1;z<N;z*=2)for(let i=0;i<N;i++)if(!(i&z))Z[i]+=Z[i|z];
 const E=Array.from({length:N},(_,v)=>v?Z[v]+Z[v-1]-2*Z[v|(v-1)]:Z[0]);
 let best=-Infinity;
 if(B[0])for(let u=0;u<N;u++)if(A[u])best=Math.max(best,Z[0]-Z[u]);
 for(let c=0;c<k;c++){
  const bit=2**c,L=bit*2,M=N/L,max=new Float64Array(M);
  for(let t=0;t<M;t++){
   for(let V=t;;V=(V-1)&t){const v=V*L+bit;max[V]=B[v]?E[v]:-Infinity;if(!V)break;}
   for(let z=1;z<M;z*=2)if(t&z)for(let V=t;;V=(V-1)&t){
    if(!(V&z))max[V]=Math.max(max[V],max[V|z]);if(!V)break;
   }
   for(let U=t;;U=(U-1)&t){
    const T=t*L,pay=max[t^U];if(pay!==-Infinity)for(let l=0;l<L;l++){
     const u=U*L+l;if(!A[u])continue;
     const O=Z[T+(l|bit)]+Z[T+(l|(bit-1))]-2*Z[T+L-1];
     best=Math.max(best,Z[u]+pay-2*O);
    }
    if(!U)break;
   }
  }
 }
 return best;
}
function brute(W,A,B){
 let out=-Infinity;
 for(let u=0;u<W.length;u++)if(A[u])for(let v=0;v<W.length;v++)if(B[v]){
  let t=0;
  for(let r=0;r<W.length;r++)
   if(((r&u)===u)!==(((r+1)&v)===v))t+=W[r];
  out=Math.max(out,t);
 }
 return out;
}
let seed=27989;const rnd=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed>>>24;};
let tests=0;
for(let k=1;k<=7;k++)for(let n=0;n<36;n++){
 const N=2**k,W=Array.from({length:N},()=>[-1,0,1][rnd()%3]),A=Array.from({length:N},()=>rnd()%3!==0),B=Array.from({length:N},()=>rnd()%4!==0);
 if(mixed(W,A,B)!==brute(W,A,B))throw Error("mixed mismatch");
 tests++;
}
return tests;
})());
```
