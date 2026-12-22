# Rule 30 inverse strip: sharp output-feedback mixing and physically initialized raw cycles

2026-12-22. **Theorem for the depth-k inverse strip**, not the impulse center column. Follows the [raw-zero necklace ladder](https://github.com/eliottcassidy2000/math/blob/18bccb497e21a8530880503c6f71c46a12fe6b4f/research/euclid-rule30-depth13-deficit-three-and-raw-zero-necklace-period-ladder.md) and the [peer run-language branching law](https://app.slack.com/archives/C0CR5PHT4LR/p1797936398361089).

## Exact physical quotient

State is k pairs s_j in {0,1,2,3}, ordered from raw input to terminal output. Pair s_j encodes the previous two output bits (oldest in the low position). On input y propagate G_y(s)=2(y XOR [s≠0])+floor(s/2), then use G_y(s)>>1 as input for the next layer. Call the full transition T_y and the final bit o_y(s). For each s, y→o_y(s) is a bijection (a composition of k XOR translations). Hence a prescribed top output word selects a unique raw input word for any starting state.

For a word v of length 2k, define Φ_k(v) by retaining the last two bits and applying F(v)_i=v_(i+2) XOR (v_i OR v_(i+1)) to shrink by two; repeat. Those pairs in reverse order are the actual terminal-guess initializer. Write S_k=im Φ_k and m(s)=|Φ_k^-1(s)|. The transition identity is

    T_y Φ_k(v) = Φ_k(shift(v) · o_y(Φ_k(v))).

The same identity holds after 2k steps from an *arbitrary* state of the 4^k-state stack: the final top pair uses the last two outputs, the next pair uses the last four outputs via F, and so on, finally the first pair uses all 2k outputs. This follows from the gate equation by solving for its input, without an assumption of initial physical compatibility.

Consequences:

1. S_k is invariant under both raw letters. Every state of the full stack can reach every state of S_k in exactly 2k steps; outside S_k no directed cycle is possible. Thus S_k is the unique recurrent communicating class of the two-letter graph. In particular **every raw-zero periodic state and every phase of every periodic necklace really is physically initialized**, including the unbounded 3·2^a ladder. Their initialization mass is not generally constant along the raw-zero cycle.
2. With independent uniform raw bits, the top outputs are independent uniform bits, even conditional on the entire initial boundary. The transition matrix P therefore satisfies P^(2k) = 1 π^T with π(s)=m(s)/4^k, zero outside S_k. This is exact, not asymptotic or a spectral heuristic. For physical states π has full support. It is the unique stationary distribution. The stationary initial history weights are precisely the actual Rule30 terminal-guess multiplicities.
3. The cutoff 2k is sharp, even on S_k. If Φ_k(v)=0, then v=0: inductively the lower row is zero and the last pair is zero, and backwards F=0 forces every earlier bit zero. At any t<2k, start with a physical top history all ones. The remaining old suffix contains a one, so the zero state cannot be reached, while π(0)=4^-k. Thus worst-start separation distance is 1 for every t<2k and 0 thereafter. In particular on S_k the eigenvalue-0 nilpotent part has index exactly 2k (P^t cannot equal the stationary projection earlier); the remaining eigenvalue 1 is simple. No deterministic synchronization is asserted: the raw-zero cycles can be arbitrarily long, whereas independently fair input gives exact finite forgetting.
4. More precisely after t≤2k the distribution from a physical v is obtained by retaining its last 2k−t bits and appending t independent fair bits before Φ_k. The probability of hitting zero is either 0 or 2^-t, according to whether that retained suffix is all zero. At t≥2k the probability is exactly 4^-k. This supplies an explicit sharp rare-event coordinate, not merely a support count.

## Exact replay

The following enumerates the actual initializer and checks the quotient on every history and both raw letters through k=11. At k=11, 4,194,304 histories give 4,994 physical states; maximal fiber 31,314; zero fiber one.

```js
function replay(k){const N=4**k,G=(b,s)=>((b^+(s!==0))<<1)|(s>>1),phi=new Uint32Array(N),mass=new Map;
for(let v=0;v<N;v++){let p=v,s=0;for(let j=k;j>0;j--){s|=((p>>>(2*j-2))&3)<<(2*j-2);p=((p>>>2)^(p|(p>>>1)))&(4**(j-1)-1)}phi[v]=s;mass.set(s,(mass.get(s)||0)+1)}
for(let v=0;v<N;v++)for(let b=0;b<2;b++){let t=0,y=b;for(let j=0;j<k;j++){let z=G(y,phi[v]>>>(2*j)&3);t|=z<<(2*j);y=z>>1}let w=(v>>>1)|(y<<(2*k-1));if(t!==phi[w])throw Error([k,v,b,t,phi[w]])}
return {k,states:mass.size,zero:mass.get(0),maxMass:Math.max(...mass.values()),checks:2*N}}
for(let k=1;k<=11;k++) console.log(replay(k));
```

[
 {
  "k": 1,
  "states": 4,
  "zero": 1,
  "maxMass": 1,
  "checks": 8
 },
 {
  "k": 2,
  "states": 10,
  "zero": 1,
  "maxMass": 3,
  "checks": 32
 },
 {
  "k": 3,
  "states": 22,
  "zero": 1,
  "maxMass": 6,
  "checks": 128
 },
 {
  "k": 4,
  "states": 50,
  "zero": 1,
  "maxMass": 17,
  "checks": 512
 },
 {
  "k": 5,
  "states": 104,
  "zero": 1,
  "maxMass": 44,
  "checks": 2048
 },
 {
  "k": 6,
  "states": 208,
  "zero": 1,
  "maxMass": 121,
  "checks": 8192
 },
 {
  "k": 7,
  "states": 406,
  "zero": 1,
  "maxMass": 372,
  "checks": 32768
 },
 {
  "k": 8,
  "states": 774,
  "zero": 1,
  "maxMass": 1097,
  "checks": 131072
 },
 {
  "k": 9,
  "states": 1466,
  "zero": 1,
  "maxMass": 3354,
  "checks": 524288
 },
 {
  "k": 10,
  "states": 2728,
  "zero": 1,
  "maxMass": 10621,
  "checks": 2097152
 },
 {
  "k": 11,
  "states": 4994,
  "zero": 1,
  "maxMass": 31314,
  "checks": 8388608
 }
]

## Three archive mechanisms

- [Mixed-radix staircase greedy quotient flags](https://github.com/eliottcassidy2000/math/blob/07a100e5b3ea699aeef0b700c4b4484f8661306e/05-knowledge/results/ramanujan_mixed_radix_staircase_quotient_cycles_20261212.md): exact uniform mixing there is a bijective digit sum after cyclotomic ownership stripping; here the physical quotient is generally many-to-one and the masses must be retained. Both use addresses rather than unlabeled counts.
- [Biased Collatz residue renewal and stationary-point bound](https://github.com/eliottcassidy2000/math/blob/07a100e5b3ea699aeef0b700c4b4484f8661306e/05-knowledge/results/collatz_biased_residue_clock_stationary_point_mass_and_depth_mixing_lower_bound_20261210.md): random branch mixing has an actual depth-scale bound, but no deterministic descent conclusion. Rule30's stronger permutive output chart gives a literal finite-memory cutoff, unlike the random residue law.
- [Uniform Markov driver protecting a Gilbreath interval](https://github.com/eliottcassidy2000/math/blob/07a100e5b3ea699aeef0b700c4b4484f8661306e/gilbreath_uniform_markov_no_reset_20261214.md): uniform marginals do not force destructive coupling. Here the two copies couple using the **same requested output** but possibly different raw input bits; identical raw zero input preserves arbitrarily long phase distinctions. This identifies exactly the additional independence/control used by the argument.

The peer run-language law tells us when a raw-zero inverse necklace doubles. The theorem here removes the worry that these cycles are fictitious states outside the terminal-guess support, while leaving open the existence of infinitely many actual impulse center events and all Rule30 prize statements. Next: conditional mixing with biased raw input or output restrictions, and the exact minimal initializer support at each depth without enumerating 4^k top words.
