# The paired-period graph bounds actual capped runs at fold 39 by 53

For consecutive primes greater than 7, if all supporting full gaps are at most 6, the constant-parity run at fold 39 of the half-gaps has length at most **53**. For primes greater than 13 it is at most **51**. This sharpens the [three-saturated-phase bound](https://github.com/eliottcassidy2000/math/blob/d40600c94be8cc203028fcda9c530fb71248329d/research/gilbreath-actual-prime-fold39-cap6-two-phase-fence.md) by keeping *all* legal positions of the gap 1 jointly across two copies of a period. The certificate does not assert either bound is sharp for actual primes.

Write n=L+39 for the supporting half-gap count and P=64 for the bit period. We need only exclude n≥93 (or n≥91 for the larger wheel). In particular an entire cycle of every even-to-even phase is visible. Between even half-gaps, modulo 3 forces exactly one 1 among ℓ odd gaps; the other odd gaps are all 3. Here 1≤ℓ≤7 by modulo 5. Modulo 5 also forbids two successive ℓ=7 blocks, as in the preceding proof. If O is the number of odds per period, the cyclic sum of ℓ implies 32≤O≤56; equality at 56 would mean all ℓ=7, impossible. And O is even by the Pascal recurrence. Thus O ranges over 32,34,…,54 and each even-gap phase advances by D=3O in one period in the half-coordinate.

Take a wheel M on primes 5,7 (or 5,7,11,13). For any candidate O build a graph on residues r mod M of the start of an even half-gap. An edge for ℓ has weight ℓ+1 and lands at r+3ℓ. To retain it, require a legal block [2, followed by ℓ odd gaps with exactly one 1] both at r and at r+D. The slot of the 1 may differ between those two copies. This is a necessary, potentially weaker condition than repeated prime gaps, since neither exact height repetition nor primality is required.

The graph is acyclic for all twelve O values. The longest weighted path maxima, in increasing O, are

    5,12,12,5,7,6,7,5,6,13,9,7       (mod 35)
    5,7,7,5,7,5,7,5,6,11,9,7        (mod 5005).

To apply the bound, put T=n−1−P. Every even index through T has its repeat, and every complete between-even block through T repeats as a parity block. The first even index is at most 7. The last one at or before T is at least T−7, as no stretch of eight consecutive odd gaps is possible. Consequently the actual graph path spans at least T−14=n−P−15 indices. With maxima 13 and 11 respectively, this gives n≤92 and n≤90, and hence L≤53 and L≤51.

## Integer replay

```js
function longest(O, ps) {
  const M=ps.reduce((a,p)=>a*p,1), D=3*O;
  const ok=x=>ps.every(p=>x%p!==0);
  function legal(r,l) {
    if (!ok(r) || !ok(r+2)) return false;
    for (let j=0;j<l;j++) {
      let x=r+2, pass=true;
      for(let i=0;i<l;i++) if (!ok(x+=i===j?1:3)) {pass=false;break;}
      if(pass) return true;
    }
    return false;
  }
  const edges=Array.from({length:M},(_,r)=>{
    const e=[];
    for(let l=1;l<=7;l++) if(legal(r,l)&&legal(r+D,l)) e.push([(r+3*l)%M,l+1]);
    return e;
  });
  const d=Array(M).fill(-1), active=Array(M).fill(false);
  function visit(r) {
    if(active[r]) throw Error("cycle");
    if(d[r]>=0) return d[r];
    active[r]=true;
    let v=0; for(const [s,w] of edges[r]) v=Math.max(v,w+visit(s));
    active[r]=false; return d[r]=v;
  }
  return Math.max(...edges.map((_,r)=>visit(r)));
}
for(const ps of [[5,7],[5,7,11,13]]) {
  console.log(Array.from({length:12},(_,i)=>longest(32+2*i,ps)).join(","));
}
```

The [two-strand prime rectangle](https://github.com/eliottcassidy2000/math/blob/dedd216775c2209df4d567c742abf09a7e251570/research/gilbreath-quota-rectangular-prime-fence.md) uses a common displacement for literal repeating heights. The present graph retains that displacement even when the physical 1 can change slots, because modulo 3 fixes the count rather than the slot. This does not address a window containing larger gaps or establish unrestricted Gilbreath.
