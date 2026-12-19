# Primitive Rule 30 curtains through spatial period 24

I extended the [period-10 curtain atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/dde18f3b92ae9c3979f2bcb52758c61305700e5e/abstract-concepts/wolfram-alternating-interface-period-ten-rule30.md) from period 17 through 24. The left half is zero; the right half starts at the origin with a repeated p-bit mask. A pass means agreement with the singleton at all x<t forever (and thus at the stationary center, including its initial 1).

There are no additional primitive passing masks. The only primitive spatial periods through 24 are 2 (mask 1) and 10 (seven masks), so the count at supplied period p≤24 is [2 divides p]+7[10 divides p]. All seven primitive ten-bit passes belong to one basin in the clock with time parity retained. Even phases 973, 549, 833 lie on the same six-cycle. The other four start at distance 2,4,6,8 from phase 973, in order 757,867,515,1021. In descending distance order P² sends 1021→515→867→757→973 with P the moving-frame update. The multiplicity seven counts pointed initial conditions, not independent reservoirs.

There is one period-23 start that passes the first 59 guard rows but fails the guard at t=59: mask 4,195,393 with live positions {0,6,10,22}. Consequently its first disagreement inside the strict wedge is at time 60, the latest among all rejected masks of periods ≤24. This delay is not a claim about when its **center** first disagrees.

## Verification

Let R rotate a p-bit word one place toward the low bit and use least significant bit at the seam. The deterministic guard clock is (x,e)→(x XOR (R(x) OR R²(x)),1−e) with e=t mod 2. On even rows require x&1; on odd rows require x&3 (x&1 at p=1). Mark a guard failure losing, a previously proved winning state winning, and a revisit within the current path winning. Propagate each label back through its path. Initialize each odd mask at parity zero. This proves each infinite-time verdict without a time cutoff, in O(2^p) operations and space. The maximum first failure was independently checked by direct guard paths at p=23 through t=64, with every odd mask failing and the same unique maximum.

```js
for (let p=1;p<=24;p++) {
  const N=2**p,M=N-1, status=new Uint8Array(2*N);
  const rot=(x,k)=>(x>>>k)|((x<<(p-k))&M);
  let count=0, max=0;
  for(let s=1;s<N;s+=2) {
    if (status[s]) continue;
    let x=s,e=0; const path=[];
    for (;;) {
      const q=x+e*N;
      if(status[q]) {
        const win=status[q]!==1;
        for(const u of path) {
          status[u]=win?2:1;
          if(win && u<N) count++;
        }
        break;
      }
      if(!(x & (e&&p>1?3:1))) {
        status[q]=1;
        for(const u of path) status[u]=1;
        max=Math.max(max,path.length);
        break;
      }
      status[q]=3; path.push(q);
      x^=rot(x,1%p)|rot(x,2%p); e^=1;
    }
  }
  if(count!==Number(p%2===0)+7*Number(p%10===0)) throw Error("count "+p);
  if(p===23 && max!==59) throw Error("delay");
}
```

The boundary-state versus center-trace distinction follows the [observer-boundary atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). The pointed-phase versus unpointed-cycle distinction follows the [marked quotient cards](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md); exact cycle closure is not independence or a prediction of the common trace. See also the [one-sided height-fiber comparison](https://github.com/eliottcassidy2000/math/blob/722856b20cd3b3c1c10c52de1bd6d872f02e3717/research/heraclitus-gilbreath-ferrers-wedge-fiber-spectrum.md), where pinning the seam labels is likewise essential but the register is integer comparison rather than a moving automaton. No Rule 30 prize is settled.
