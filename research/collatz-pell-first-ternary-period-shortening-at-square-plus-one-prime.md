# The first ternary shortening is at the prime 19,131,877 = 4374²+1

The [parent-period check through 97](https://github.com/eliottcassidy2000/math/blob/af2ea131db84de9107bf8df8230ec904f313cca5/research/collatz-pell-refinement-preserves-prime-to-three-phase-periods.md) found no 3-primary clock. This is forced much further, but it is not an all-prime law. For **both** marked Pell charts, the first prime where the unshortened stride has 3-divisible period is
     
    p₀=19,131,877=4·3^14+1=(2·3^7)^2+1.
     
The periods are 9 on the 5/13 dyadic subray and 36 on the 12/13 chart. Raising the stride by one ternary digit gives periods 3 and 12; raising it by at least two digits gives 1 and 4. The audited 82/83 marks are already beyond those two digits. This is about the order of the retained Pell state, not necessarily the smaller period of a particular square mask.

## Why nothing earlier is possible

Both fixed odd strides in the [original certificate](https://github.com/eliottcassidy2000/math/blob/992ec2e253f7ff877ba835202d82d38b9de12957/research/collatz-shared-prefix-82-cross-prime-phase-gluing-13-29.md) have 3-adic valuation 12. The extra factor 32 on 5/13 does not alter it. At an odd unramified prime, the norm-one unit group has order p−χ_p(D): in the split case the two coordinates are reciprocal elements of F_p^×, and in the inert case this is the kernel of the field norm. To retain a factor of 3 after the fixed stride, p−χ_p(D) must be divisible by 3^13. A nonunit starting point cannot increase the orbit length. In the ramified case the norm-one group has order 2p (the units are ±1 plus a nilpotent direction), so it introduces no factor of 3 for p≠3. Neither chart is ramified at 3.

Thus only integers p≡±1 mod 3^13 need to be tried before p₀. For an odd prime the multiplier of 3^13 is even. Every earlier candidate has the displayed factor:
     
    3188645 : 5
    3188647 : 7
    6377291 : 71
    6377293 : 13
    9565937 : 1063
    9565939 : 179
    12754583 : 101
    12754585 : 5
    15943229 : 17
    15943231 : 1123
    19131875 : 5
     
Trial division up to 4374 verifies p₀ prime. Both discriminants split there. The displayed orders follow by modular multiplication: at 5/13 the stride raised to 9 is identity and not at exponent 3; at 12/13 exponent 36 is identity but neither 18 nor 12 is. The marked starting norm is a p₀-unit on each chart, so these are also the periods of the actual state, not just the stride.

## Lifts to every p₀-adic precision

Let g be the correctly marked unshortened stride. Modulo p₀², the two values of g^n at their base orders are respectively
     
    (1, 15272937·p₀),   (1, 14991442·p₀)
     
in the basis 1,√D. Each second coefficient has exact valuation one. By the binomial expansion at an odd prime, the valuation of g^(n p₀^j)−1 grows by exactly one per j: if v_p(u−1)=a≥1 then the first term of u^p−1 has valuation a+1 and every other term has larger valuation. The starting points are units, so multiplication by them does not erase this digit. At precision p₀^s the exact parent periods are **9 p₀^(s−1)** and **36 p₀^(s−1)**, and a ternary mark still divides out exactly the same power of 3. The p-adic lift and the ternary shortening commute in this marked frame.

### Exact replay

Use the helpers ending at `row` from the linked cross-prime certificate, omitting its opening wrapper. Append:

```js
const p0=19131877n,K=3n**13n;
const earlier=[[3188645,5],[3188647,7],[6377291,71],[6377293,13],[9565937,1063],[9565939,179],[12754583,101],[12754585,5],[15943229,17],[15943231,1123],[19131875,5]];
for(const [v,f] of earlier)if(v%f||f<=1||f>=v)throw Error("factor");
for(let h=2n;h<=12n;h+=2n)for(const a of [-1n,1n]){
 const p=h*K+a;if(p<p0&&!earlier.some(([v])=>BigInt(v)===p))throw Error("candidate gap");
}
for(let d=2n;d*d<=p0;d++)if(p0%d===0n)throw Error("prime");
for(const k of [0,1]){
 const r=row(k);if(val(r.Odd,3n)!==12||r.D%3n===0n||r.N%p0===0n)throw Error("stride or norm");
 const order=k===0?9n:36n;
 const g=(m)=>power(r.D,normOne(r.D,m).U,r.Odd*(k===0?32n:1n),m);
 const id=n=>String(power(r.D,g(p0),n,p0))==="1,0";
 if(!id(order)||id(order/3n)||k===1&&id(order/2n))throw Error("order");
 const w=power(r.D,g(p0*p0),order,p0*p0);
 if(w[0]!==1n||w[1]!==p0*(k===0?15272937n:14991442n))throw Error("lift");
}
```

Three archive transfers: [the ternary Berggren tree](https://github.com/eliottcassidy2000/math/blob/9027b8e807787d3ed09d86687d963deac16a698f/05-knowledge/results/ternary_berggren_20260925.md) for keeping a ternary address separate from an underlying route; [the mod-19 table seam](https://github.com/eliottcassidy2000/math/blob/9027b8e807787d3ed09d86687d963deac16a698f/research/collatz-table-overlap-along-arcs-and-the-mod19-seam.md) for shared local phases without shared integer vertices; [the quartic eight-phase temporal bank](https://github.com/eliottcassidy2000/math/blob/9027b8e807787d3ed09d86687d963deac16a698f/research/heraclitus_quartic_alias_temporal_eight_phase_max_law.md) for first identifying which clock can even be observed. This is an orbit-period theorem, not a Collatz descent theorem.
