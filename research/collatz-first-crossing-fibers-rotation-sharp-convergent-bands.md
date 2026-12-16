# A rotation bound for Collatz first-crossing fibers, sharp to constant error at convergent times

This joins [the local multiplicity-one criterion](https://github.com/eliottcassidy2000/math/blob/4c1615517c6d9068a207f110e357b605606ce330/research/collatz-variable-first-crossings-injective-short-height-bands.md), [the nested balanced-word collision construction](https://github.com/eliottcassidy2000/math/blob/44d55ffe521c4fa4a0449a4603efb00a26c7746e/research/heraclitus_collatz_marked_return_spacing_first_crossing_collisions_20261216.md), and the [ternary rotation test](https://github.com/eliottcassidy2000/math/blob/d8a44dddb4fb657a3fb23226c93aec4a016515a4/research/collatz-signed-return-bohr-test-and-ternary-mantissa.md). It gives a quantitative interpolation between no collisions in narrow bands and order-K collisions in wide bands. This is about true first passage below a **common height cutoff**, not merely a multiplier threshold.

Use either shortcut rail T_s. Consider one nonrepeating orbit or a finite segment with distinct heights. For sources in [X,X+L], X≥Y≥1, count those first crossing strictly below Y at the same endpoint, in at most K steps. Set α=log₃2 and
```
w = (log(1+L/X) + K/(3Y−1))/log 3 .
```
For any reduced p/q with |α−p/q|≤1/q² the fiber size is at most ceil(K/q)(qw+3). More precisely, break K into consecutive blocks with lengths q_i drawn from such denominators (allow q_i=1). The upper bound is **Kw + 3·(number of blocks)**.

## Proof of the upper bound

All sources sharing a target lie on the same excursion above Y, with their positions determined by their crossing clocks; their span in time is at most K−1. Start at the earliest source x₀. For any source at position j, log₃ x_j=log₃ x₀+a_j−jα+ε_j, with integer odd count a_j. The signed carry ε_j is monotone of one sign and has total variation at most K/((3Y−1)log 3), since every pre-exit height is at least Y. So each jα modulo one lies in a single circular arc of length at most w. The use of monotonicity pays one carry width, not two. The case w≥1 is automatic.

Each block of q consecutive rotation points differs by at most 1/q on the circle from a translated uniform q-grid: the translation absorbs the block's starting index, and the j-th displacement inside it is at most j|α−p/q|. Enlarging the arc at both endpoints gives upper count qw+3. Shrinking gives the companion lower count qw−3 for an unperturbed orbit of q rotation points. Sum the upper bounds for any block decomposition; a partial last block may instead be padded for the ceiling form. In particular an Ostrowski decomposition with convergent denominators makes the loss explicitly additive, rather than multiplying by K.

## Matching finite integer examples

For any 1<a<b<3 and any large convergent denominator q, on either rail there is a finite positive orbit with distinct states, a scale N with log N asymptotic to q log 2, and a common first exit below Y=4N/5 such that at least
```
q log₃(b/a) − 5
```
starts from [aN,bN] share that exit with horizons at most q+2. The matching upper bound at horizon q+2 is q log₃(b/a)+O(1), by the preceding theorem (one q block and at most two singleton times). The construction also permits intervals depending on q, with a bounded absolute additive loss, if a and b stay in (1,3).

Construct q prescribed steps with bare multiplier staying in [1,3): choose an odd step when the current multiplier is below 2, and an even step otherwise. The logarithms base three of the successive multipliers, at j=0,…,q−1, are exactly the rotation by −α on the circle. Append two even steps. The prescribed word fixes one seed residue modulo 2^(q+2). Choose a positive representative of size 2^(q+2) times a polynomial in q. All prefix slopes are distinct, so excluding O(q²) representatives suffices to prevent equal heights. All intermediate affine carries are O(q), uniformly on the two signs, since ratios of prefix multipliers within the balanced word are bounded, including the last two steps. Thus all q+1 balanced heights stay above 4N/5 and the final multiplier is below 3/4, guaranteeing the common first exit on one of the last two arrows. Trim the target phase arc by 1/q at each end to absorb the O(q/N) difference between the logarithms of actual and bare heights; the q-grid lower estimate now gives the displayed loss of five.

Unlike the log-order construction for a factor-two band, this identifies the leading constant and handles shrinking relative widths. For q=84 the exact rational-band replay with a=9/8 and b=7/4 gives 34 positive-rail sources and 33 negative-rail sources, crossing below 4N/5 together at step 85 on each chosen trajectory. This is a finite construction, not a claim that an infinite escaping orbit has such an excursion.

## Archive crosswalk

The [marked-path atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md) points to keeping cumulative logs on the same path. The [necklace cut checker](https://github.com/eliottcassidy2000/math/blob/edf2cf7620cdb1a5d5323b80016fabd4437e4d4d/05-knowledge/results/circulant_necklace_bijection_20261020/verify_necklace_bijection.py) suggested preserving the time cut after passing to a circular chart; [polygon clocks](https://github.com/eliottcassidy2000/math/blob/edf2cf7620cdb1a5d5323b80016fabd4437e4d4d/05-knowledge/results/runner_area_clock_20261020j/check.py) suggested comparing phase gaps, not just their ordering; and [aliquot versus Collatz memory](https://github.com/eliottcassidy2000/math/blob/edf2cf7620cdb1a5d5323b80016fabd4437e4d4d/05-knowledge/results/collatz_aliquot_lehmer_five_20260927.md) supplied the non-transfer warning that a finite residue orbit does not supply an infinite integer continuation. No unrelated conclusion from those sources is used.

```js
const mod=(x,m)=>(x%m+m)%m;
function build(q,s){
 const word=[];let A=1n,B=1n;
 for(let i=0;i<q;i++){
  if(A<2n*B){word.push(1);A*=3n;}else word.push(0);
  B*=2n;
 }
 word.push(0,0);
 let b=0n;
 const step=x=>x%2n===0n?x/2n:(3n*x+s)/2n;
 for(let i=0;i<word.length;i++){
  let y=b;for(let j=0;j<i;j++)y=step(y);
  if(Number(mod(y,2n))!==word[i])b+=1n<<BigInt(i);
 }
 const n=b+(100n+BigInt(q*q))*(1n<<BigInt(word.length));
 const x=[n];for(let i=0;i<word.length;i++){
  if(Number(mod(x.at(-1),2n))!==word[i])throw Error("parity");
  x.push(step(x.at(-1)));
 }
 const J=x.findIndex(y=>5n*y<4n*n);
 if(J<q+1||J>q+2||new Set(x).size!==x.length)throw Error("exit");
 return [x.slice(0,q).filter(y=>8n*y>=9n*n && 4n*y<=7n*n).length,J];
}
for(const s of [1n,-1n])console.log(String(s),build(84,s));
```
