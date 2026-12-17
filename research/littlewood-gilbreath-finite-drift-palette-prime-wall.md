# An actual-prime run bound for a finite palette of accumulated drift

**New statement.** Exact periodicity of consecutive gaps is not required for a CRT run cap. It is enough that the accumulated offset from a progression at the marked block boundaries takes at most k values, in any order. For fixed k the unconditional cap below is O_k((log(2S))^k), where S is the reference block stride. Under a Cramér-scale gap cap this becomes O_k((log log X)^k) for a fixed block size, in the subclass described below.

## Lemma: kill all branches at the same mark

Let S be a positive integer and E a finite nonempty set of distinct integers. Suppose that at each j in a consecutive interval of length M there is a prime p_j = a+jS+e_j, e_j in E. Choose distinct primes q_e not dividing S, one per e, and assume each p_j exceeds max q_e. Simultaneously solve

    j = -(a+e) S^(-1)  (mod q_e),  for each e in E.

By CRT there is a unique class of j modulo Q=∏q_e. No j in this class can have a prime in the palette, irrespective of how e_j is chosen. Hence M≤Q−1. More generally one prime can cover a whole subset of E if those offsets are equal modulo that prime; assign distinct primes to such subsets and the same argument uses only their product. The additional lower bound on p_j is necessary to exclude equality with a sieving prime.

For k=|E| fixed, the kth smallest prime not dividing S is O_k(log(2S)), and at most (1+o(1))log S as S→∞. Indeed, if fewer than k primes up to y failed to divide S then log S≥θ(y)−(k−1)log y. Use θ(y)~y, with y=(1+ε)log S for each fixed ε>0. Thus the cap is O_k((log(2S))^k), with limsup leading constant at most one on the log^k S scale as S→∞. This elementary upper bound does not assert the exponent is optimal for k>1.

The order of quantifiers matters. It is not enough to find some obstruction somewhere on each candidate rail. All candidate rails must be blocked at the **same marked boundary**. CRT synchronizes the local obstructions.

## Application to a noisy Gilbreath band

Start with the earlier [overlapping Pascal exact-band cap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-overlapping-pascal-hot-runs-prime-logarithmic-cap.md) (its older pinned proof move is the [isolated Pascal cap](https://github.com/eliottcassidy2000/math/blob/a94474c84204e807a0088d885ecd8cb0cccab72e/research/littlewood-gilbreath-isolated-gap-pascal-run-cap.md)). Write the actual consecutive-prime half-gaps in a supporting interval as B+H x_i+η_i, with x_i binary, 0≤η_i≤U, and H>2^d U. At depth d≥1, a sustained output above 2^(d−1)U implies (1+shift)^d x=1, because the binary output with the noise removed is 0 or H and the first absolute-difference error is at most U, doubling at most thereafter. Hence the binary tape repeats with period P equal to the least power of two >d, wherever both addresses in the period comparison belong to the support.

Take consecutive complete P-gap blocks starting at a marked prime a. If w is the number of high bits in a block and E_j is the sum of the first j blocks' full-gap noise minus j c for some fixed integer c, then the marked actual primes satisfy

    p_j = a + j S + E_j,   S = 2(PB+Hw)+c.

If the set of E_j has cardinality k, the lemma applies. For example, a nonperiodic noise sequence that is a discrete difference of a finite-state height at the block boundaries has just such a palette; no repetition of height states is required. For fixed P and a uniform prime gap bound G, if at least k+1 block boundaries are present, a repetition of E_j expresses S as an average of actual block strides. In particular 0<S≤P G, so Cramér’s G=O(log² X) gives the claimed bound, with the sieving primes certainly below X for large X. The same proof gives O_(k,P)((log X)^k) under any positive-power gap cap, or just G≤X on [X,2X]. If the segment is too short to repeat a state, the count is already at most k. This transfer uses physical prime positions, not independence of digit signs or a prime model.

The crucial additional hypothesis is bounded **accumulated** error, not bounded individual noise. A bounded noise tape can have unbounded running residuals after every putative constant per-block correction. The result therefore does not meet the general run exclusions in [Chase–Hunter–Tao's inverse theorem](https://arxiv.org/abs/2607.08712) and does not prove Gilbreath.

## Exact two-offset small wheel

For E={0,2}, gcd(S,15)=1 and primes above 5, the 3/5 screen has exactly two dead residues modulo 15. Neither 3 nor 5 can divide both candidates, so their assignments must be opposite. The two CRT index classes differ by 8/S modulo 15 up to sign. Their smaller circular separation d determines the longest wheel-surviving run: 14−d. Exactly:

| S mod 15 up to sign | d | max marked boundaries |
| --- | --- | --- |
| 1 | 7 | 7 |
| 2 | 4 | 10 |
| 4 | 2 | 12 |
| 7 | 1 | 13 |

This table is sharp for the wheel, not a claim that all four extrema occur on consecutive primes. The cap itself applies to actual primes. It can be checked with:

```js
const sharp={1:7,2:10,4:12,7:13};
for(let a=0;a<15;a++)for(let S=1;S<15;S++){
 if(S%3===0||S%5===0)continue;
 const dead=[];
 for(let j=0;j<15;j++)
   if([0,2].every(e=>(a+j*S+e)%3===0||(a+j*S+e)%5===0))
     dead.push(j);
 if(dead.length!==2)throw Error([a,S,dead]);
 const d=dead[1]-dead[0];
 if(Math.max(d,15-d)-1!==sharp[Math.min(S,15-S)])throw Error([a,S,d]);
}
```

The transferable move from the [marked Mondrian suffix](https://github.com/eliottcassidy2000/math/blob/2c19427d3b656a2df6f8338b4cb73e54410ec5d3/research/mondrian-square-ladder-exact-critical-layer-law.md) is to put all branches at a common observable address before discarding their type. There it is one occupancy lattice site at different running times; here it is one block index reached by a choice of modular obstructions. The mechanisms share that ordering of the calculation, not an arithmetic identity.
