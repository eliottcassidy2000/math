# The cap-three one-load lift is an XOR of disjoint exact-peak windows

The [short-prefix polynomial proof](https://github.com/eliottcassidy2000/math/blob/49d451a3fd23bf1415cc807f0e05e78530b86255/research/heraclitus-gilbreath-one-load-short-prefix-exact-lift.md) gives the length-independent phase test. Combining it with the [exact maximum-survival lemma](https://github.com/eliottcassidy2000/math/blob/651616a9d205370f9a26e2a4eb1b1005059e7870/research/gilbreath-binary-lane-exact-maximum-survival.md) removes the need to calculate a Boolean polynomial or try parity seeds at all. It explains how a boundary gate can require many height-three sites under a prescribed parity.

Take a one-load gate tape of T bits with last nonzero row all ones at depth t<T. Set P to the next power of two strictly larger than t and write T−t=Pu+r with 0≤r<P. Extend the gate by Δ^t b=1, as in the previous proof. If a phase modulo P has t consecutive original gates zero, call it z; there is at most one such phase. For t=0 use z=0. For any admissible height parity p (Δ^t p=1), put h_i=p_i+2q_i.

**Exact test.** If z does not exist or is not a bit-submask of r, no cap-three lift reaches a hot final apex. Otherwise the apex is hot iff an odd number of the windows
`[z+Pj, z+Pj+t],  j a bit-submask of u`
have q equal to p at every site. The windows are pairwise disjoint. In particular *every* admissible parity admits some lift in an allowed phase, and the minimum number of height-3 sites with that parity is precisely the number of ones of p in any one named window. If parity is free, one height-3 site suffices.

## Proof

The recurrence Δ^t b=1 determines the next gate from its t predecessors and the previous gate from its t successors. A given periodic solution need not visit the zero t-word; if z exists it is unique modulo P. Indeed every repeated length-t state gives a period by deterministic backward and forward continuation, whereas the least period is P: Δ^P b=0, and any proper divisor of P divides P/2≤t, which would force Δ^t b=0. At t=0 the convention is immediate.

At depth t a height-3 value requires the initial t local gates to be zero and all its t+1 initial heights to be in {0,3}, by exact maximum survival. In that case their scale-three XOR condition equals Δ^t p at the site and is automatically 1. Thus that output's height-3 indicator is exactly the claimed window test. The final apex is the XOR of these indicators over the submasks of T−t by the [last-gate certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/5888ce60b29d395411dd53621e08ee30d4d833f8/concepts/local-update-global-read/gilbreath-one-gate-exact-height-three-lift-test.md). The submask with low part z is exactly z+Pj with j a submask of u, and since t<P the windows do not overlap. The parity vector on each window is the same because p also repeats with period P. One must realize at least one full named window, so its number of 3s is a lower bound. Set all upper bits outside that one window to zero and use q=p on the chosen window; every unchosen window has at least one p=1 and fails. For free p choose the window's t+1 bits to contain a single 1 on the Pascal support, and continue bidirectionally; this is admissible and realizes the one-peak claim.

**Counting the gate seeds.** The zero initial t-word generates a period-P solution. Its P translates are exactly the seeds for which z exists, since a specified zero window determines the entire solution. Their z values run bijectively through the P phases. Thus among all 2^t gate seeds there are exactly 2^popcount(r) seeds admitting any hot lift, with every permissible parity admissible for each of them. This includes the t=0 convention. The count is over gate seeds of the stated last active depth, not over all binary tapes of length T.

## Exact probability and guard budget

Condition on any admissible parity p, and choose the upper bits independently fair. If the phase is allowed, K=2^popcount(u) window successes are independent with probability 2^{−(t+1)} each. The hot probability is exactly
`[1−(1−2^(−t))^K]/2`.
For independently uniform heights in {0,1,2,3}, multiply by 2^{−(T+1−t)}, the probability of admissible parity (the affine recurrence leaves t free initial bits). These are gate-model probabilities, not estimates for prime-derived rows.

If a guard can force an upper bit to zero but cannot change the prescribed parity, the exact number of guards guaranteeing cold is K in an allowed phase and zero otherwise. One guard at any p=1 site in each participating window kills every success. If a window has no such guard, one can realize it while making every other window fail, so no smaller bank works. The role of a protected site is controlled here by the actual integer height, not the gate path's visit count.

## Replay

For t=0,…,3 and all T with t<T≤7, the disjoint-window rule was independently checked against every height word over {0,1,2,3} for every gate seed.

```js
function seq(t,seed,n){
 let a=Array.from({length:t},(_,i)=>(seed>>i)&1);
 for(let i=t;i<n;i++){let x=1;for(let j=0;j<t;j++)if((j&t)===j)x^=a[i-t+j];a.push(x);}
 return a;
}
function above(a,b){
 while(b.length){
  a=b.map((g,j)=>Math.abs(a[j]-a[j+1])-2*(g===1&&Math.min(a[j],a[j+1])===0&&Math.max(a[j],a[j+1])>=2));
  b=b.slice(1).map((x,j)=>x^b[j]);
 }
 return a[0]>=2;
}
for(let t=0;t<=3;t++)for(let T=t+1;T<=7;T++)for(let g=0;g<2**t;g++){
 const b=seq(t,g,T),D=T-t;
 for(let m=0;m<4**(T+1);m++){
  const a=Array.from({length:T+1},(_,i)=>(m>>(2*i))&3);
  let p=a.map(x=>x&1);for(let k=0;k<t;k++)p=p.slice(1).map((x,i)=>x^p[i]);
  let hit=0;if(p.every(x=>x===1))for(let i=0;i<=D;i++)if((i&D)===i&&b.slice(i,i+t).every(x=>x===0)&&a.slice(i,i+t+1).every(x=>x===0||x===3))hit^=1;
  if(above(a,b)!==Boolean(hit))throw Error("window mismatch");
 }
}
```
