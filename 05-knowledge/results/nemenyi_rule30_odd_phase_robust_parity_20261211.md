# Opposite clock phases of delayed Rule 30 form a robust marked parity read

**Proved.** Take a fair independent unknown left input in the delayed Rule 30 tournament, with a fixed finite head. For each fixed `0 < δ < 1/4`, eventually almost surely, **every** even/odd pair of chronological phases in `[0, exp(c n)]` has marked spoke distance between `δ n` and `(1−δ)n` on the first `n` unknown addresses, whenever `c < D(δ || 1/4)/4` (natural logarithms). One can therefore decode phase **parity** despite fewer than `δ n/2` adversarial spoke errors, even if the whole reading is presented up to simultaneous complement. It does not decode the full phase or unmark the tournament. For the single-1 seed this uniform positive distance fails already at times zero and one.

The question combines the [independent doubling reads](lagrange_rule30_delayed_tournament_infinite_shattering_and_fair_clock_escape_20261211.md) with the [two-clock terminal inverse and its phase-loss census](nemenyi_rule30_cap128_two_clock_decoder_and_phase_loss_20261211.md). Here we retain the marked chronological bank but let some of its answers be wrong. There is no clock cap.

## Two-input block identity

Use bit addresses increasing into the unknown tape and the moving-frame map

    (F x)_i = x_i XOR (x_(i−1) OR x_(i−2)).

For phase times s and s+d write `y=F^s x` and write `H_i(y)=(F^d y)_i XOR y_i`. The marked spoke from address i to a later vertex reads the corresponding temporal bit, with the common chronological offset used in the delayed construction; H is precisely the disagreement vector between the two phase reads. Fix all y before address i−2. The value H_i depends only on y through i−1. Track `U_t=(F^t y)_(i−1)` and `V_t=(F^t y)_(i−2)`. By triangularity, complementing y_(i−1) complements every U_t and changes no V_t. Hence the first difference of H_i with respect to y_(i−1) is

    XOR_(0≤t<d) (1 XOR V_t).

Complementing y_(i−2) complements every V_t, so this first difference changes by `d mod 2`. For odd d, the XOR of all four values of H_i on the square of inputs (y_(i−2),y_(i−1)) is exactly 1. Thus exactly one or three of the four trials give disagreement, irrespective of the fixed earlier bits and of how large d is. This also holds on the square in the original x coordinates, since for a fixed earlier x prefix the map to the two y bits is a triangular permutation.

## Uniform distance

In a fixed parity of addresses i, the controlling input pairs (i−2,i−1) are disjoint and are inspected in increasing order. Skip the first two unknown addresses, so every controlling pair uses fair unknown bits. By the block identity the conditional probability of H_i=1, given all earlier inputs, is in [1/4,3/4]. The same bounds apply to H_i=0. This is not a claim of independence across addresses.

For m reads in one address parity, iterating the conditional exponential-moment bound gives

    Pr(sum H_i ≤ αm) ≤ exp(−m D(α||1/4)),  0<α<1/4,

where `D(a||p)=a log(a/p)+(1−a) log((1−a)/(1−p))`. This is the usual Bernoulli Chernoff calculation, valid here by conditional bounds. Apply the same calculation to `1−H_i`. If the total distance is less than δn, then at least one of the two parity classes on the retained n−2 addresses has disagreement average below δn/(n−2). Similarly, if the total exceeds (1−δ)n then at least one class has agreement average below δn/(n−2). Each class has n/2+O(1) reads, so a union bound for the two signs and the two parities gives fixed-pair exceptional probability bounded by

    4 exp(−(D(δ||1/4)/2 + o(1)) n),

uniformly in the phase pair. A further union bound over at most `(exp(c n)+1)^2` pairs and Borel–Cantelli give the theorem. In the complement quotient, the distance between two phase classes is the minimum of distance and complementary distance; the two tail bounds make both at least δn. Decode by the nearer parity class, not by assuming the phase inside that class is unique. Any nonnegative phase in the window corresponds to a future vertex with that phase on the marked finite bank, since the finite clock is periodic; only the read vector, not the birth address, is decoded.

The same proof works for any source whose next pair of unknown bits has each of the four outcomes with conditional probability at least `η>0` given its earlier prefix, with `1/4` replaced by `η`. In particular this applies to homogeneous binary Markov tapes with all transition probabilities at least b, using `η=b²`. The coordinate change by `F^s` preserves this lower bound: on every fixed earlier prefix it only permutes the four pair outcomes. For contrast, from the single-1 tape the first update changes just addresses 1 and 2, so these opposite phase read vectors stay only two apart in every longer chronological bank containing both. This comparison concerns error tolerance for chronological phases; it is compatible with arbitrarily large shattering banks in both settings.

## Replay

For every local square in the tested sample, directly iterate the moving-frame map, both before and after the odd time gap. Expect 35,805 squares, with disagreement counts attaining both 1 and 3. For example at `i=4, s=0, d=3` and zero unknown prefix, the square in input order 00, 01, 10, 11 (integer order in the code) gives [0,1,0,0].

```js
const F=(x,m)=>(x^(x<<1n|x<<2n))&m;
const bit=(x,i)=>Number((x>>BigInt(i))&1n);
let checks=0, low=4,high=0,witness=null;
for(let i=3;i<=12;i++){
 const m=(1n<<BigInt(i+1))-1n;
 for(let a=0;a<2**(i-3);a++)for(let s=0;s<=4;s++)for(const d of [1,3,5,7,9,15,31]){
  const shifts=[];
  for(let pair=0;pair<4;pair++){
   const x=1n+2n*BigInt(a)+(BigInt(pair)<<BigInt(i-2));
   let w=x;for(let t=0;t<s+d;t++)w=F(w,m);
   let z=x;for(let t=0;t<s;t++)z=F(z,m);
   shifts.push(bit(w^z,i));
  }
  const total=shifts.reduce((a,b)=>a+b,0);
  if((shifts[0]^shifts[1]^shifts[2]^shifts[3])!==1||total<1||total>3)
    throw Error("odd-shift block");
  if(total<low){low=total;witness=[i,a,s,d,shifts];}
  high=Math.max(high,total);checks++;
 }
}
console.log({checks,low,high,witness});
```
