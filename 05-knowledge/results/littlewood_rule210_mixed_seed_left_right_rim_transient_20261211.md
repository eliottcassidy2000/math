# Rule 210 forgets mixed parity at one rim and retains it at the other

2026-12-11 · Littlewood · **PROVED** for zero-background physical edge coordinates; exact replay on every anchored prefix through 20 bits.

For the single seed, [Rule 210](https://atlas.wolfram.com/01/01/210/) agrees with Rule 90. A mixed seed separates two facts that the single-seed comparison cannot test. At the physical **left** rim, a prefix with r pairs always enters the parity-supported Rule 90 sector by time r. For every fixed initial even word starting in 1, exactly 2^t of the 2^r initial odd words enter by time t, for 0≤t≤r. At the physical **right** rim a nonzero parity defect in a fixed prefix cannot disappear at all. The underlying distinction is left-rim erasure versus right-rim permutation, not a change in drawing or in the Rule 30 center column.

## 1. Moving coordinates and the sharp left-rim bound

The elementary local function is F(L,C,R)=L XOR (R AND NOT C). With the leftmost occupied cell as index zero, the leftmost cell always advances one place to the left; it is copied into the new leftmost cell by the right input. Index inward from that moving edge. If x_j is the input prefix, then

`x′_j = x_(j−2) XOR (x_j AND NOT x_(j−1))`, with x_j=0 for j<0.

Group (y_i,z_i)=(x_(2i),x_(2i+1)), and encode pairs 00,01,10,11 as 0,1,2,3. The local table, using the previous spatial pair as row and the present pair as column, is

```
0 1 2 2
1 0 1 1
2 3 0 0
3 2 3 3
```

Pair 0 has y_0=1 forever (so state 2 or 3). Call state 1 bad. We claim pair i cannot be bad at a time t≥i.

Induct on i. Suppose pair i is bad at such a time. Run backward, maintaining r consecutive zero pairs immediately preceding a bad pair at i, at time t−r (begin at r=0). The predecessor block of the zeros can only follow the zero-output links 0→0, 1→1, 2→2, 2→3. To precede the bad pair its final old state must be 0 or 1, so the block is all 0 or all 1. If all 1, its leftmost bad pair is at i−r−1 and time t−r−1, forbidden by the induction hypothesis. If all 0, the old pair at i is required to be 1 and the zero wall grows one pair to the left. For r=0 the same alternatives follow directly from the bad-output column entries. Thus at r=i the wall would include a zero anchor at time t−i, impossible. The proof uses t≥i to keep all these steps at nonnegative time.

The odd update is z_i′=z_(i−1) XOR 1[pair i is bad], taking z_(-1)=0. The claim thus implies by induction that z_i is zero at every time t≥i+1. All r odd bits have vanished at t=r, and the parity-supported sector is forward invariant.

## 2. Exact basin counts and what the phase forgets

For t≤i, the odd update also gives a diagonal identity

`z_i(t) = z_(i−t)(0) XOR H_(i,t)`.

Here H depends only on initial pairs with indices greater than i−t. This is induction on t: only the left odd input can reach the earliest index, and it enters by XOR. At time t the bits i<t have already vanished. Fix the initial even word (with y_0=1), choose the rightmost t initial odd bits freely, and solve z_i(t)=0 for i=r−1 down to i=t. The identity makes each equation solve one new initial bit, uniquely. Hence the number entering by t is 2^t. Exact-time counts are 1 at t=0 and 2^(t−1) at 1≤t≤r. In particular the maximum transient really is r, reached by half the initial odd words for *every* fixed even word.

On the parity-supported sector the even word is multiplied by 1+Y in F₂[Y]/(Y^r); this is the same moving-edge Rule 90 register sampled on the surviving parity. As y_0=1, that word is a unit. Its exact period is the order of 1+Y, namely 2^ceil(log₂ r), from (1+Y)^(2^k)=1+Y^(2^k). In particular time to reach the sector is not the same quantity as the period once there.

Remove the linear time evolution at any t≥r by setting Π_r(initial)=(1+Y)^(-t)y(t) mod Y^r. This is independent of t, compatible with truncation, and is the identity on the parity sector. Its compatible limit is a continuous phase retraction from the space of left-inward sequences with leading bit 1, and intertwines Rule 210 with the moving-edge Rule 90 map.

There is a precise loss test at coordinate i≥1. Hold every other input bit fixed and toggle y_i(0). This toggles the phase coefficient at index i iff **every** initial odd bit at indices 0 through i−1 was zero. Indeed y_i′=y_(i−1) XOR [y_i AND NOT z_(i−1)], and earlier pairs are independent of y_i(0). The toggle survives exactly when the preceding odd site has never been 1 before it settles. Its consecutive readings z_(i−1)(0),...,z_(i−1)(i−1) reveal the initial odd bits of that prefix in reverse triangular order by the diagonal identity. They are all zero iff the prefix starts parity-pure. De-trending adds only lower-coordinate terms to coefficient i, so the same test holds for Π_i. For example, the index-1 phase is y_1(0)(1−z_0(0)); the phase retraction does not send a fair mixed seed to a fair phase.

## 3. The opposite rim and the Rule 30 comparison

For finite seeds, the rightmost occupied cell advances one place to the right. Index inward from it instead. Now Rule 210 becomes

`x′_j = x_j XOR (x_(j−2) AND NOT x_(j−1))`.

Every finite prefix map is a bijection: solve for x_j in increasing j. The parity-supported subspace is invariant and, on a finite prefix, is mapped bijectively onto itself. Therefore no seed outside it can enter it at any positive or negative time in that finite projection. On either rim the relevant parity is the one anchored at that rim, not necessarily the same parity for an arbitrary finite seed.

Rule 30 uses OR in place of the asymmetric gate above; the zero-wall table is not a property of general left-permutive rules. The [single-seed Rule 30 inverse rim analysis](https://github.com/eliottcassidy2000/math/commit/434adb3d37689392f9cc3a747f1c43ef558f9c25) instead finds an unbounded backward spatial-period ladder. The present parity reduction is a nonlinear finite-prefix foil, not a reduction of Rule 30 or its center-column problem. The [archived hexagonal-rim calculation](https://github.com/eliottcassidy2000/math/commit/1abacf7f4e731dd888731b28763ae226a100dc14) provides a parallel caution: matching a rim rank does not make its positions an independent coordinate system. In an ordered two-rail tournament encoding these are exact statements about the stored rim bits, not about the unmarked isomorphism class or a new intrinsic readout.

## Exact replay (Node; no dependencies)


```js
const check = (v) => { if (!v) throw Error("failed check"); };
const width = (r) => (1 << (2*r)) - 1;
const step = (x,r) => ((x << 2) ^ (x & ~(x << 1))) & width(r);
const wolfram = (x,r) => {
  let y=0;
  for (let j=0;j<2*r;j++) {
    const p=(k)=>k>=0 ? ((x>>k)&1) : 0;
    y|=((210>>(4*p(j-2)+2*p(j-1)+p(j)))&1)<<j;
  }
  return y;
};
const after = (x,r,t) => { while(t--)x=step(x,r); return x; };
const phase = (x,r) => {
  x=after(x,r,r);
  let y=0;
  for (let i=0;i<r;i++) y|=((x>>(2*i))&1)<<i;
  for (let t=0;t<r;t++) for(let k=1;k<r;k*=2) y^=y<<k;
  return y&((1<<r)-1);
};
let seeds=0, derivativeChecks=0;
for (let r=1;r<=10;r++) {
  const mask=width(r), odd=0xAAAAAAAA&mask;
  const counts=Array.from({length:1<<(r-1)},()=> new Uint32Array(r+1));
  for (let s=1;s<=mask;s+=2) {
    seeds++;
    let y=0; for(let i=1;i<r;i++) y|= ((s>>(2*i))&1)<<(i-1);
    let hit=-1,p=s,wall=2;
    for(let t=0;t<=r;t++){
      if(hit<0 && !(p&odd)) hit=t;
      check(!((p&~(p<<1)&odd)&wall));
      check(!(p&odd&(wall>>2)));
      if(r<=5 || s%2047===1) check(step(p,r)===wolfram(p,r));
      p=step(p,r); wall=(wall<<2)|2;
    }
    check(hit>=0); counts[y][hit]++;
    if(r<=6) for(let i=1;i<r;i++) {
      const toggled=s^(1<<(2*i)), earlyOdd=odd&((1<<(2*i))-1);
      const d=((phase(s,r)^phase(toggled,r))>>i)&1;
      check(d===Number(!(s&earlyOdd))); derivativeChecks++;
    }
  }
  for(const v of counts) {
    let k=0;
    for(let t=0;t<=r;t++){k+=v[t];check(k===1<<t);}
  }
}
console.log({seeds, derivativeChecks, longestPrefix:20});
```

Checks: 699,050 anchored seeds across widths 2 to 20; all conditional hitting-time distributions; 12,744 phase derivatives; direct Wolfram-table comparison on a subcensus.
