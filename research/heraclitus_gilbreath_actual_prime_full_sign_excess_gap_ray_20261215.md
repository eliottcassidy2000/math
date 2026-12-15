# Gilbreath: simultaneous full-sign fibers are an exact excess-gap ray through 224743

**PROVED:** uniform conditional deformation lemma and its two-state wall law. **FINITE-EXACT:** the entire real full-sign fiber, after anchoring 2,3,5, through the 20,001st prime. This is neither an all-depth theorem nor a pair of consecutive-prime sequences.

The [one-terminal result](https://github.com/eliottcassidy2000/math/blob/25d1c86d18d15d0dce09e6fa5d17336c09db68e2/research/gilbreath_actual_terminal_prime_first_tie_pins_full_signs_20261215.md) fixes all earlier labels. Letting the address at 11 move and then letting later labels follow it gives a different answer. It is an actual-prime baseline for the [synthetic full-sign alias](https://github.com/eliottcassidy2000/math/blob/4757dce1eb44884446489bf638bd779bab4864e0/research/gilbreath_full_sign_and_residue_alias_binary_tapes_20261215.md) and the [wheel-through-seven family](https://github.com/eliottcassidy2000/math/blob/ea673986aa16dcdb55ff5e93707632e8b3edf0b0/research/gilbreath_full_sign_alias_through_seven_sharp_walk_cap.md), but uses the exact excess of each actual gap above two, not a binary signal.

## Uniform lemma

Start with 2,3 and positive even gaps g thereafter. Suppose the original absolute-difference triangle has left wall 1 at every positive depth being considered. Fix 2,3 and replace each later gap by
`g_t = 2 + (1+t/2)(g-2)`, for real `t > -1`.
The entire ternary comparison board (including ties) is unchanged. On the left wall the value is `1+t b_r`, with `b_1=0` and `b_{r+1}=b_r XOR [E_r=2]`, where `E_r` is the original first off-wall value in row r.

Indeed all first-row tail comparisons are unchanged because the tail gaps undergo the same increasing affine map. At depths at least 2 every off-wall entry scales by `lambda=1+t/2`; on the first row the only driver used by the left wall is the gap 3→5 in the actual tape. More generally the wall-one premise at depth 2 forces that first even gap to be 2, so it is unchanged. The wall-one premise also says every subsequent driver E_r is 0 or 2. At a zero driver the fold is unchanged; at a driver 2 the signed difference in the deformed board has the same sign as before because `2+t` exceeds both 1 and `1+t`. The fold swaps those two states. These comparisons are strict for t>-1. No global prime bound is inferred.

## Exhaustive classification on the checked domain

With zero-based labels p_n, the deformed label for n≥1 is
`p_n + t((p_n-3)/2-(n-1))`.
In particular 7 stays fixed and the label at 11 is 11+t. The first tie on the right edge ending at 7 pins 7 once 2,3,5 are fixed. After the label at 11 is specified, induction uses the first tie on every subsequent right edge to uniquely recover the next label: until that tie its coefficient is ±1 and previous labels are already fixed. This argument applies to an arbitrary real input with the same signs, not just a prime-labelled input. The replay below checks the first-tie pivots and wall-one property through p_20000=224743. Hence the uniform lemma supplies all points of the fiber with t>-1. The fourth-depth comparison at 11 is the positive difference `(2+t)-1`; t≤-1 is excluded. Thus for prefixes from p=11 through p=224743 the fiber is exactly this half-ray after anchoring the first three labels. The same classification holds at any later depth reached by both proof hypotheses, but neither is proved to persist.

## Modular and wheel consequences

For integer modulus M, matching the entire triangle modulo M is exactly `t in M Z`, since the address at 11 reads t directly and all label slopes are integral. For M even a positive multiple of M gives strictly increasing odd tail labels, matching every comparison and every mod-M cell, with wall value `1+t` at depth four. At M=210 all transformed labels after 7 remain coprime to 210, because the actual prime baseline does. At M=2310 the residue at the address 11 forces primality to pin that address: t>0 would make it a larger multiple of 11. Fixed finite residue information and positivity alone still do not pin it. The wall-one baseline is actual primes; the rival is a surrogate, not a counterexample to Gilbreath. The sign-plus-wheel arithmetic test identifies a single decisive mark on this classified finite fiber.


## Exact two-mark cone when only 2 and 3 are anchored

One can also free the label at 5. Write x for that label and y for the label at 11. The whole real fiber on the checked range (prefix end at least 11) is
`x > 4,   y > 4x-10`.
The label at 7 is `2x-3` and, for n≥1, all recovered labels are
`3 + (n-1)(x-3) + ((p_n-3)/2-(n-1))(y-3x+6)`.

Proof: put `a=(x-3)/2` and `lambda=(y-3x+6)/2`. Change each even prime gap g to `2a+lambda(g-2)`. The depth-two wall comparison at initial label 5 requires `2a-1>0`. Up to label 11 the tie at 7 gives the two equal gaps `2a`; the comparison sign at depth four then requires `2lambda>2a-1`. These are precisely the two displayed inequalities and entail lambda>0. Conversely the transformed first-row gaps preserve their internal comparisons; every off-wall cell at depth at least two is scaled by lambda. The wall starts at 1, then `w=2a-1` at row 2. The subsequent wall steps hold this value at each zero driver and exchange `w` with `2lambda-w` at every original driver 2. Both values are strictly between 0 and 2lambda, so every wall comparison has exactly the reference sign. The proof of uniqueness is by first ties as above.

The two named coordinates are an integral parametrization: integral labels iff x and y are integral, and equality of full mod-M boards iff `x=5 mod M, y=11 mod M`. In particular if the y-mark is prime and 0 modulo 11, then y=11 and the open interval `4<x<21/4` already forces x=5 for integral tapes. No primality at later labels is used. The one-mark modular guard collapses both real degrees of freedom only after imposing integrality.

## Replay (plain JavaScript)

```js
const L=20000,N=330000,B=new Uint8Array(N+1),P=[];
for(let i=2;i<=N;i++)if(!B[i]){
  P.push(i); for(let j=i*i;j<=N;j+=i)B[j]=1;
}
const A=new Int32Array(L+1);
let free=[],badWall=[];
for(let n=0;n<=L;n++){
  let x=P[n],prev=A[0],tie=0; A[0]=x;
  for(let r=1;r<=n;r++){
    const old=A[r]; x=Math.abs(x-prev); A[r]=x; prev=old;
    if(!x&&!tie)tie=r;
  }
  if(n>=2&&!tie)free.push(P[n]);
  if(n&&x!==1)badWall.push(P[n]);
}
console.log(P[L],free,badWall); // 224743, [5,11], []
```

**Strengthening:** Odd-versus-even parity gives a strict unit margin at every left-wall comparison. The entire affine family therefore preserves signs at all depths without any wall-one assumption; only completeness of the fiber still needs future terminal ties. In particular the same mod-210 surrogate extends along the whole actual prime tape. [Proof and replay](https://github.com/eliottcassidy2000/math/blob/f71cb16580417b4d04de9f8a1f10666eac5e798d/research/heraclitus_gilbreath_affine_sign_cone_without_wall_one_20261215.md).
