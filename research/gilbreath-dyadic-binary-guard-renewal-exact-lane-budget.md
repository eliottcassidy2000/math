# Dyadic Gilbreath guard renewal: the exact lane score

The [shared binary suffix theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/42775245446f16504d6c437736c22f51982e1e0c/abstract-concepts/gilbreath-shared-binary-suffix-many-capped-appends.md) spends a finite prefix of old binary pulses to cool an entire capped append batch. On the suffix *after* cooling, record the order of the unused pulses: it gives an exact worst-case renewal score.

Let the old edge have length n; let k=2^s be the number of appends. At a common depth d suppose all k new rows and the old row are binary; suppose the old row remains binary through its end (and the common depth exists in all rows). The entire southeast staircase stays binary, as in the shared-guard proof. Write u_i for the old bits on d≤i<n and v_i for the final bits on d≤i<n+k. The append relation is c_r(i+1)=c_r(i) XOR c_(r−1)(i); equivalently the older bit is the forward binary difference of the newer bits. Composing k differences and using the characteristic-two identity (1+S)^k=1+S^k gives
```
u_i = v_i XOR v_(i+k)       (d ≤ i < n).
```

Thus the final suffix is an exact bank of k independent path lifts, one path per depth residue mod k. In each lane integrate the old bits with initial bit zero, count the resulting ones w, and let ℓ be the number of vertices in that lane. Its two candidate words are complements. From the old suffix alone the exact feasible minimum of renewed ones is Σ min(w,ℓ−w), and the exact maximum is Σ max(w,ℓ−w). If one physical phase bit per lane is known, the renewal count is exact, not a bound. These are sharp among all binary continuations compatible with the old suffix: the k initial bits of the final lane words can be set freely, earlier rows are recovered by binary differences, and hence this yields an entire binary append triangle. Actual capped prefixes may restrict which of those k-bit phase words is reachable, so the minimum is universally safe but may be pessimistic for a named prefix.

The score always dominates ceil(Σu_i/2): every old pulse has endpoints of opposite final bits, and each final bit is incident to at most two old edges. But order can make the gap unbounded. A lane with exactly one old pulse at its midpoint has min(w,ℓ−w) equal to half the lane length (rounded down). The same pulse at its end may force only one. A scalar pulse counter cannot tell those cases apart.

For arbitrary k the inverse still has exactly k binary boundary degrees of freedom, but u_i is the XOR of the v_(i+j) for submasks j of k, and the lane decomposition above need not survive. Counting incidences gives renewed weight at least ceil(Σu_i / 2^popcount(k)). In particular batching at a power of two avoids exponential loss in the number of set bits. This is a renewal read, not a theorem that future actual prime gaps continually replenish it.

## Replay (all binary suffixes through six sites, batches 1, 2, 4)

```js
function read(u,k){
  let lo=0,hi=0,states=[];
  for(let j=0;j<k;j++){
    let w=0,b=0,len=1;
    for(let i=j;i<u.length;i+=k){b^=u[i];w+=b;len++}
    lo+=Math.min(w,len-w);hi+=Math.max(w,len-w);states.push([w,len]);
  }
  return [lo,hi,states];
}
function append(r,b){
  const v=[b];for(const x of r)v.push(v.at(-1)^x);return v;
}
for(const k of [1,2,4])for(let n=0;n<=6;n++)for(let x=0;x<2**n;x++){
 const u=Array.from({length:n},(_,i)=>x>>i&1);let lo=Infinity,hi=-1;
 for(let y=0;y<2**k;y++){let v=u;
  for(let r=0;r<k;r++)v=append(v,y>>r&1);
  if(!u.every((b,i)=>b===(v[i]^v[i+k])))throw Error("transport");
  const w=v.reduce((a,b)=>a+b,0);lo=Math.min(lo,w);hi=Math.max(hi,w);
 }
 const z=read(u,k);if(z[0]!==lo||z[1]!==hi)throw Error("lane extrema");
}
```
