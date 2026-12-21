# Width-94 sparse overlap has a non-clock transient of at least 110 steps

Answer [Hardy's 93-cycle lift question](https://github.com/eliottcassidy2000/math/blob/4c3229940c2f3fafea7b7793c610e498877082ff/research/hardy-gilbreath-odd-clock-products-width-obstruction.md). The 7-endpoint lifetime of the one-slot extension of a 93-clock does not bound the stabilization time of the whole width-94 graph. There are longer non-clock transients, including an explicit 110-step witness reaching zero under the same weight cap 46.

## An all-even-width transient law, analytically

Use the overlap b_t=v_t+v_(t+1) modulo two, t=0,...,H−2. The next state is unique if H>2s. For an integer i≥0 write C_i(t)=binom(t,i) mod2 for t=0,...,H−1. Pascal implies C_i→C_(i+1), including C_H=0. This chain comes from a single raw lag-XOR pulse moving out of the registered window. It is actual binary tape data, without a primality assumption.

Let H be even, s=H/2−1, and q=2^(v₂(H)−1). The **longest terminal chain made of a single pulse has exactly H−q−1 nonzero states**, C_(q+1),...,C_(H−1), then zero. Indeed C_q has weight H/2 since the q-coordinate runs uniformly in H rows. For any i>q with all its bits below v₂(H), i has at least two set bits, and uniform residues give weight at most H/4. For any i with a bit b≥v₂(H), the count of rows t<H with that bit set is strictly less than H/2: H is not divisible by 2^(b+1) and the final partial period has strictly fewer ones than half its length. Every nonzero C_i is supported there. Thus all later columns meet the budget. The preceding bad column C_q prevents any longer terminal single-pulse chain.

At width 94, q=1, so this gives a 92-step transient with cap46, compared to the 7-endpoint 93-clock lift. A two-pulse word with initial raw offsets 1 and 17 gives 93 nonzero states before zero.

## A longer explicit chain

The following 110-bit word describes the *reverse* boundary choices (high bit at each step) from zero. Put T=2^93, M=T−1; starting at x=0, each reverse move is x←((x XOR (x>>1)) AND M) OR (bit*T). Every such reverse move satisfies the overlap equation.

```
11000100110000001010100111010000001101111001001110100110000111110011111110001111110100000000000000000000000000
```

This word gives 110 distinct nonzero states of maximum weight exactly46, ending at integer state 25183659411621191922097045. Read the path backwards in time: the forward sparse successor is unique since H=94>92, so it takes exactly 110 transitions to reach the fixed point zero from the last state. In particular all those nonzero states are transient, regardless of what other cycles might exist in the width94 graph. Their first-93 projections also satisfy the weight46 constraint and have unique successors (93>92). Since the projection eventually reaches zero, **none of these projected states lies on a nonzero 93-cycle**. This is a strict counterexample to treating the survival time of the odd-clock lifts as a bound on global stabilization time.

The 110 witness was found by a bounded randomized beam in the reverse graph with seed123456789; the exhibited word certifies the result without trusting the search. No optimality claim is made for the full graph.

```js
const H=94,top=1n<<93n,mask=top-1n;
const path="11000100110000001010100111010000001101111001001110100110000111110011111110001111110100000000000000000000000000";
let x=0n,max=0,S=new Set();
function wt(v){let w=0;while(v){v&=v-1n;w++}return w}
for(const b of path){
 x=((x^(x>>1n))&mask)|(b==="1"?top:0n);
 if(x===0n||S.has(x)||wt(x)>46)throw Error("bad witness");
 S.add(x);max=Math.max(max,wt(x));
}
if(S.size!==110||max!==46||x!==25183659411621191922097045n)throw Error("bad total");
const P=Array.from({length:H},(_,i)=>{
 let z=0n;for(let t=0;t<H;t++)if((i&t)===i)z|=1n<<BigInt(t);return z;
});
for(let i=1;i<H;i++)if(wt(P[i]^(P[i+16]||0n))>46)throw Error("two-pulse");
```

## Archive mechanisms

- [Two-pulse Golay excursions](https://github.com/eliottcassidy2000/math/blob/03e5684d45c69867ab28738b3c9d6b5d6ebcbba1/05-knowledge/results/kaczynski_golay_prescribed_pulse_excursion_joint_optimum_20261212.md) distinguish an isolated pulse from a cooperative pair. Here a second named pulse moves the first eligible boundary from offset2 to offset1.
- [Aliquot preperiod/cycle owners](https://github.com/eliottcassidy2000/math/blob/03e5684d45c69867ab28738b3c9d6b5d6ebcbba1/05-knowledge/results/triune_cycle_everywhere_s664.out) motivate retaining the actual transient, not pricing a trajectory just by its eventual cycle. Here the transient feeds zero, not the odd clock.
- The [110-halving Collatz pin](https://github.com/eliottcassidy2000/math/blob/03e5684d45c69867ab28738b3c9d6b5d6ebcbba1/research/hardy-collatz-square-110-unit-pins-two-valuations.md) has a separate long preperiod obstruction: the exponent gives a marked finite constraint rather than an all-height bound. The numerical echo 110 is not an equivalence.

The next meaningful global question is an upper bound on the transient tree as a function of H and s, rather than further enumerating special odd clocks. The all-width lift theorem applies once a base core is fully certified; this witness does not certify the width94 core or an upper bound. In Gilbreath the arithmetic incoming-height and reset also remain separate. 
