# A single fold strip gives full odd-composite support at linear depth

[Weil's valuation-layer theorem](https://github.com/eliottcassidy2000/math/blob/4d16c93169bad573883f493da4480dbfa0554c62/research/weil_gilbreath_odd_prime_power_valuation_layer_apex_support_20261214.md) preserves the minimum valuation at every power of one odd prime with one frozen inner strip. Different primes can want incompatible signs at the same gate. Full composite support does **not** require preserving all those valuations at each gate. Instead keep every prime alive and reserve different rows to accumulate its boundary observations.

**Theorem.** Let \(m>1\) be odd. Start with \(r\) raw increments of the top half-gap tape, and suppose that for every prime \(p\mid m\) the *interior* \(r-2\) increments contain at least one entry nonzero mod \(p\). The entry may differ for different primes, and there need not be any unit modulo \(m\) in the input. If \(r-2\ge W(m)\) as below, then one common frozen inner strip has free boundary signs whose apex residues fill all of \(\mathbf Z/m\). This is a certificate over arbitrary positive lifts of the fixed top residue window, not over alternative actual prime windows.

Write the distinct prime-power factors in decreasing order \(p_i^{a_i}\), \(1\le i\le k\). Set \(m_i=m/\prod_{j<i}p_j^{a_j}\), \(L_i=m_i-1\), and \(B=2+\lceil\log_2(k+1)\rceil\). Recursively set \(W_{k+1}=B\) and \(W_i=2(W_{i+1}+L_i)\); \(W(m)=W_1<6m\). The single-prime bound is not an improvement on the sharper prime-power result. For \(m=15\) this certificate uses \(W=52\) inner positions.

## Keep the primes alive, one boundary at a time

Use the standard two-boundary representation from the valuation-layer theorem: the inner row is differenced with any chosen entry signs; its two signed edge values provide independent forcing terms for the two outer strips. The signs of the outer strip terms can be assigned independently by successive suffix products of the free boundary signs. The same inner signs are used modulo the whole \(m\). The two initial extremes contribute additional terms that need not be used in the lower bound.

At an inner row of width \(w\ge B\) which is nonzero modulo each \(p_i\), at most **one** entry-sign assignment modulo global reversal can make its whole successor zero for any particular \(p_i\). Such an extinction requires every signed entry equal modulo \(p_i\), and, since the row is nonzero and the prime is odd, that pins all relative signs. Optionally fix the relative sign of one adjacent pair: there are still \(2^{w-2}>k\) assignments, so avoiding all extinction events is possible. In particular, if a boundary entry is nonzero for a chosen prime, its pair sign can be fixed to keep that edge nonzero at the next row while still preserving all other primes somewhere. This does not ask other primes to keep their valuation or their current edge.

When starting stage \(i\) at width \(w\ge W_i\), at least one of the two nearest-edge distances of a nonzero \(p_i\)-entry is at most \(\lfloor(w-1)/2\rfloor\). Until reaching that edge, the front moves out one place per row regardless of signs: there is one nonzero term and a zero outside it. Use safe choices on the way. Then keep that edge nonzero for \(L_i\) forcing observations by fixing its pair sign as above. Use \(L_i\) transitions for convenience, recording the current nonzero boundary at each one. The remaining width is at least \(\lceil w/2\rceil-L_i\ge W_{i+1}\), so the next stage can run. All later unused forcing entries are harmless extra summands. For the linear bound, \(W=2^kB+\sum_i2^i(m_i-1)\). For \(k\ge2\) the first factor is at least 5 and all following factors at least 3, so the sum is at most \(2m+(4m/5)/(1-2/3)=22m/5\). Also \(2^k B/m\le16/15\): at \(k=2\) the numerator is 16 and \(m\ge15\), and each added prime multiplies the denominator by at least 3 while the numerator grows by at most \(5/2\). The case \(k=1\) has \(W=2m+4<6m\).

## Force every quotient, not every gate

Let \(S\) be the final independently signed boundary sumset. If it is proper, quotient by its full translation stabilizer. This gives a cyclic quotient of order \(d>1\) dividing \(m\), in which the projected final set has trivial stabilizer. Adding \(\{-b,b\}\) for \(b\ne0\bmod d\) must increase the projected size by at least one: otherwise \(2b\) would stabilize the preceding set and therefore the final set. Let \(p_i\) be the first prime of the schedule dividing \(d\). Then \(d\mid m_i\), so stage \(i\) supplies \(L_i=m_i-1\ge d-1\) terms already nonzero modulo \(p_i\), hence nonzero modulo \(d\). The projected set must be full, a contradiction. Full support follows on the same physical strip, not by CRT-combining independently chosen chamber signs.

The replay checks nine moduli on 72 deterministic tapes, including tapes with **no interior unit mod \(m\)** for each composite with at least two distinct prime factors. A genuine consecutive-prime fixture is the 56 primes from 479 through 853: their half-gap tape yields 54 increments, and the shared strip has all 15 residues on its arbitrary lifts. Direct absolute differencing of the actual prime half-gaps gives just 1. This distinction rules out a residue-only shortcut, not any integer wall argument.

## Provenance and scope

Atlas [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) suggested retaining labeled prime layers rather than treating the profiles as interchangeable. Three other archive transfers: [June's CRT escape](https://github.com/eliottcassidy2000/math/blob/c8e1dda3061360ad75b2c04333131e8b8377452a/04-computation/crt_escape_uncoverable_macmini_20260630.py) motivates explicitly counting blocked choices rather than assuming a common sign; [the bitplane time-sharing experiment](https://github.com/eliottcassidy2000/math/blob/b96f4bb6b554d3ea95e23422d325f0a209f6a9ee/04-computation/parallel_bitplane_video.py) suggests serial time slots when simultaneous local updates get in one another's way (no compression claim carries over); [Pollock's conflicting CRT root matchings](https://github.com/eliottcassidy2000/math/blob/711f74988b8603dd797d765f8ea96e331ae08396/05-knowledge/results/pollock_two_crt_frames_cycle_content_20261210.md) warns that independently attainable local witnesses need not have a common physical address. Here the safe-row count supplies that shared strip.

The two-prime conflict in Weil's example with increments \(-4,-1\) is real; the theorem bypasses it by allocating length, not by preserving both minima. Moduli grow only to a linear fraction of depth under these hypotheses, and the support statement does not say which chamber actual primes select. In particular this does not bound the growing last-black depth or turn Hardy/Euler/Fermat's fixed-collar pulse tolls into a uniform wall result. The rational four-mode repair on 64 physical chambers and the exact randomized ternary square test are separate finite observations.

```javascript
function factors(m){
 let q=m,out=[];
 for(let p=3;p<=q;p+=2)if(q%p===0){let b=1;while(q%p===0){q/=p;b*=p}out.push([p,b]);}
 return out.sort((a,b)=>b[1]-a[1]);
}
function cover(d,m){
 const mod=(a,p=m)=>(a%p+p)%p, f=factors(m),P=f.map(a=>a[0]),J=P.length;
 const B=2+Math.ceil(Math.log2(J+1)),L=[];let tail=m;
 for(const [p,h] of f){L.push(tail-1);tail/=h}
 let W=B;for(let j=J-1;j>=0;j--)W=2*(W+L[j]);
 let row=d.slice(1,-1),terms=[d[0],d.at(-1)],counts=[];
 if(row.length<W||P.some(p=>row.every(x=>!(x%p))))throw Error("input");
 const nbr=(i,w)=>i===0?1:w-2;
 function step(keep=-1,p=0) {
   const w=row.length,F=Array(w).fill(1);
   if(keep>=0){
     const j=nbr(keep,w); if((row[j]-row[keep])%p===0)F[j]=-1;
   }
   // Fix sign at 0; with a protected edge fix both its signs.
   const fixed=new Set(keep<0?[0]:[keep,nbr(keep,w)]);
   const free=F.map((_,i)=>i).filter(i=>!fixed.has(i));
   for(let k=0;k<=J;k++){
     for(let h=0;h<free.length;h++)F[free[h]]=h<20&&((k>>h)&1)?-1:1;
     const u=row.map((v,i)=>v*F[i]),y=u.slice(1).map((v,i)=>mod(v-u[i]));
     if(P.every(q=>y.some(v=>v%q))){
       if(keep>=0&&y[keep===0?0:y.length-1]%p===0)throw Error("protected edge");
       terms.push(u[0],u.at(-1));row=y;return;
     }
   }
   throw Error("no safe row");
 }
 for(let j=0;j<J;j++){
   const p=P[j],w=row.length;
   let l=row.findIndex(v=>v%p!==0),r=w-1-row.findLastIndex(v=>v%p!==0);
   const left=l<=r;
   for(let t=0;t<Math.min(l,r);t++)step();
   for(let t=0;t<L[j];t++) {const i=left?0:row.length-1;if(row[i]%p===0)throw Error("lost p");step(i,p)}
   counts.push(L[j]);
 }
 // Missing later forcing terms cannot shrink a full sumset.
 let A=new Set([0]);
 for(const b of terms)A=new Set([...A].flatMap(x=>[mod(x+b),mod(x-b)]));
 if(A.size!==m)throw Error(JSON.stringify({m,counts,n:A.size}));
 return {m,W,counts};
}
let seed=1234, out=[],nn=0;
const rng=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(const m of [9,15,21,35,45,75,105,315,385]){
 const f=factors(m);let t=m,W=2+Math.ceil(Math.log2(f.length+1)),L=f.map(([p,h])=>{const v=t-1;t/=h;return v});
 for(let i=L.length-1;i>=0;i--)W=2*(W+L[i]);
 for(let k=0;k<8;k++){
  const d=Array(W+2).fill(0);
  if(k<4)for(let j=0;j<f.length;j++)d[1+Math.floor((j+1)*W/(f.length+1))]=m/f[j][1];
  else for(let i=0;i<d.length;i++)d[i]=rng()%m;
  const r=cover(d,m); if(k===0)out.push(r);nn++;
 }
}
console.log({nn,out});
const pp=[];for(let a=479;pp.length<56;a+=2){let b=3;while(b*b<=a&&a%b)b+=2;if(b*b>a)pp.push(a);}
const g=pp.slice(1).map((x,i)=>(x-pp[i])/2),d=g.slice(1).map((x,i)=>x-g[i]);
let row=g.slice();while(row.length>1)row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
console.log({ends:[pp[0],pp.at(-1)],actual:row[0],proof:cover(d,15)});
```
