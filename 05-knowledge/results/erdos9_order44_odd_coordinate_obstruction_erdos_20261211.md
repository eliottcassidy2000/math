# Erdős #9: a 58-prime bank still cannot cover both powers

**Finite-exact obstruction.** Let the bank contain all odd primes q with multiplicative order of 2 at most 44, plus all prime factors of the first six Fermat numbers. This is a 58-prime bank. No targets at these primes cover all exponent pairs. The conclusion holds for every subbank as well. It strengthens the [seven-prime coupled-fiber bound](erdos9_two_difference_coset_capacity_erdos_20261211.md) and is a different method from the [ten-prime full two-sheet search](https://github.com/eliottcassidy2000/math/commit/58ad97907539af615334c983a418b4e94e663208). It does not resolve [Erdős #9](https://conjectures.io/problems/erdos9-erdos-9).

## Eliminate the odd coordinates first in the calculation

The seed P is (3,5,17,257,65537,641,6700417); its possible shift periods divide 64. At a fixed difference d, a nonzero coefficient `1+2^d mod q` makes the screen one shift class mod the order T of 2, or empty. We only use pairs of differences from
```
 (1,3) and (0,d), d in {2,4,8,16,32,64}.
```
All the extra primes have nonzero coefficients on these rows. For d=3 the coefficient is 9; for positive powers of 2, a divisor of the coefficient has order exactly 2d, so is in the seed or (when d=64) cannot occur in the order-44 bank. The coefficient at zero is 2.

Fix k mod 64. At each extra q write T=2^a u, with u odd and greater than one (all the pure power-of-two orders in the range belong to the seed). The dyadic projection of its shift class is either empty or one residue mod 2^a. For an active projection, assign its full class to the largest prime p dividing u. If the sum of 1/p^v_p(T) over active classes assigned to p is less than 1 for **every** p, one can avoid all extra primes in the fiber of k mod 64. Choose the odd prime-power coordinates in increasing prime order to enough precision for all the T. At the p step the smaller coordinates are fixed, and each active class assigned there excludes at most one p-coordinate residue class mod p^v_p(T). A measure strictly below one leaves a choice. Larger choices cannot undo smaller ones. CRT gives infinitely many nonnegative shifts of the chosen dyadic class.

Thus mark a dyadic class bad if some assigned group's sum reaches one. This is only a necessary condition for the extra primes to cover that whole fiber, not a claim that every bad fiber is covered. All extra dyadic projections have periods dividing 8. Across the two differences the bad set is a mask on **16 cells**, each accounting for 8 of the 64 dyadic shifts in its row. The exact replay below yields at most **10/16 cells** for each tested pair. For (1,3), after excluding the mod-4 classes where a nonzero target at 5 catches a seed shift, at most **9/16 cells** remain bad. In this last bound the two 5-classes are adjacent: if d=1 catches k=a mod 4, d=3 catches k=a+1 mod 4. The replay keeps both rows aligned by target value before discarding odd offsets. Grouping by independent primes permits combining masks by bitwise OR. Groups whose total charge is less than 1 are discarded; only p=3,5,7 give nonempty groups of bad masks.

## The seed cannot fill the surviving portions

Use units of one full shift row, so the capacity needed across a pair is 2. A bad cell costs 1/8 of these units.

- If the target at 3 is nonzero, d=1,3 both evade 3. The five seed primes after 5 are each usable on at most one row (3 and 9 lie in different power-of-two cosets), so their total capacity is at most 1/4. If the target at 5 is zero, there is no other seed contribution, and adding 10/8 still falls short. If the target at 5 is nonzero it buys exactly 1/2 in total for its two mod-4 classes, but only the remaining bad cells can extend its coverage. The bound is 1/4+1/2+9/8<2.
- If the target at 3 is zero and the earliest nonzero target among the first five has order 4, use d=0,2. The target at 5 contributes 1/4 only at d=0. All later seed primes together could contribute at most 1/2 across the pair before coupling, but 17 cannot serve both: the coefficients 2 and 5 are in different cosets, as 5^8=-1 mod 17. The actual seed capacity is at most 5/8, and 5/8+10/8<2.
- If that earliest order is 2^m for 3<=m<=5, use d=0 and d=2^(m-1). The seed capacities are at most 2^(1-m) and 2^(-m), respectively, by the geometric order sum and cancellation at the m-th prime. Their sum is at most 3/8.
- If all first five targets are zero and both top targets are nonzero, use d=0,32: the seed covers at most 2/64 at zero and none at 32. If at least one top target is zero, use d=0,64: each covers at most 1/64. These two cases also have ample slack against the 10/8 test.

In every case there is a dyadic shift not screened by the seed and outside the bad set on its row. The odd-coordinate construction lifts it to an actual uncovered pair. This rules out a proposed CRT proof using this bank, not prime representability of any particular integer, nor a cover using higher orders.

## Replay

Run the following block as plain JavaScript, for example with Node. Trial division of 2^t-1 supplies a complete bank; first occurrence equals the exact order. All fraction comparisons in an odd-prime group use its largest p-power as an integer denominator. Subsets and extra targets which hit neither row are included automatically by the empty option.

```javascript
"use strict";
const assert = (ok) => { if (!ok) throw Error("certificate mismatch"); };
function factors(n) {
  const out = [];
  for (let p=2n; p*p<=n; p+=p===2n ? 1n : 2n) {
    if (n%p) continue;
    out.push(p);
    do n/=p; while (n%p===0n);
  }
  if (n>1n) out.push(n);
  return out;
}
function powpart(t,p) {
  let u=1;
  while (t%p===0) {u*=p; t/=p;}
  return u;
}
const seed = new Set([3,5,17,257,65537,641,6700417]);
const groups = new Map(), seen=new Set();
for (let t=1; t<=44; ++t) for (const q of factors((1n<<BigInt(t))-1n)) {
  if (seen.has(q)) continue;
  seen.add(q);
  if (seed.has(Number(q))) continue;
  const p=Number(factors(BigInt(t)).at(-1));
  const a=powpart(t,2), b=powpart(t,p);
  assert(p>2 && 8%a===0);
  if (!groups.has(p)) groups.set(p,[]);
  groups.get(p).push({q,t,a,b});
}
assert(seen.size===56); 
function popcount(x) {
  let n=0;
  for (; x; x&=x-1) ++n;
  return n;
}
function masks(ds) {
  let unions=new Set([0]);
  for (const rows of groups.values()) {
    const denom=Math.max(...rows.map(({b})=>b));
    if (rows.reduce((n,{b})=>n+denom/b,0)<denom) continue;
    const opts=rows.map(({q,t,a,b})=>{
      const chart=new Map(), coeff=ds.map(d=>(1n+(1n<<BigInt(d)))%q);
      assert(coeff.every(Boolean));
      for(let k=0,x=1n; k<t; ++k,x=2n*x%q) for(let j=0; j<2; ++j) {
        const r=x*coeff[j]%q, v=chart.get(r)??[-1,-1];
        assert(v[j]<0); v[j]=k%a;
        chart.set(r,v);
      }
      const pairs=[...new Set([...chart.values(),[-1,-1]].map(x=>x.join(",")))]
        .map(s=>s.split(",").map(Number));
      return {a,w:denom/b,pairs};
    });
    const s=new Int32Array(16), next=new Set();
    function rec(i) {
      if (i===opts.length) {
        let mask=0;
        for(let k=0;k<16;++k) if(s[k]>=denom) mask|=1<<k;
        next.add(mask);
        return;
      }
      const {a,w,pairs}=opts[i];
      for (const v of pairs) {
        for(let j=0;j<2;++j) if(v[j]>=0) for(let k=v[j];k<8;k+=a) s[8*j+k]+=w;
        rec(i+1);
        for(let j=0;j<2;++j) if(v[j]>=0) for(let k=v[j];k<8;k+=a) s[8*j+k]-=w;
      }
    }
    rec(0);
    unions=new Set([...unions].flatMap(u=>[...next].map(v=>u|v)));
  }
  return unions;
}
function maxsize(set,exclude=0) {
  return Math.max(...[...set].map(m=>popcount(m & ~exclude)));
}
const table=[[1,3],...[2,4,8,16,32,64].map(d=>[0,d])].map(ds=>maxsize(masks(ds)));
assert(table.every(x=>x===10));
const restricted=[0,1,2,3].map(a=>{
  let exclude=0;
  for(let k=0;k<8;++k) {
    if(k%4===a) exclude|=1<<k;
    if(k%4===(a+1)%4) exclude|=1<<(8+k);
  }
  return maxsize(masks([1,3]),exclude);
});
assert(restricted.every(x=>x===9));
console.log(table,restricted);
```

The first output is seven copies of 10, followed by four copies of 9. At order 45, new primes of odd order affect the p=5 obstruction without a small dyadic price. The next test should keep more of the odd shift offsets or change the coordinate assignment, rather than extrapolate this cutoff.
