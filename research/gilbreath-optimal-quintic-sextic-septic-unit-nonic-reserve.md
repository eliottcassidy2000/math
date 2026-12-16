# Minimum-support primitive Newton switches at grades five, six and seven

Start with two centered symmetric quartic units A and B. In A add both signs of radii (36,60,90,120) and drop both signs of (43,67,77,123). In B use adds (56,84,132,138) and drops (47,101,115,145). Both are from the [octic unit atlas](https://github.com/eliottcassidy2000/math/blob/8113d18485a2f736d054bda0207ca34dc6ec96c5/research/gilbreath-octic-odd-unit-on-unreserved-boards.md): equal square sums and fourth-power difference 12. View these as Laurent switch polynomials; translate the final switch to nonnegative addresses.

* **Grade 5:** (W−1)A has coefficient 1, span 247, and 32 distinct flips. Here A and WA do not share a site.
* **Grade 6:** (W−1)(WB−A) has coefficient 1, span 291, and 64 distinct flips. Both centered quartic units have fifth coefficient −2, so WB−A has grade-five coefficient 1. Its four translated components are pairwise disjoint. Translate by 144 to obtain S with addresses 0…291. Its grade-seven coefficient is 280,694,758.
* **Grade 7:** set D=6+2·280,694,758+1=561,389,523. Then W^D S(W^−1)−S(W) has coefficient 1, span D, and 128 distinct flips. For any even-r unit with next coefficient g, the reflected coefficient at grade r+1 is D−r−g (expand about 1), so subtracting the original leaves D−r−2g. Here the reflection is far enough away that there are no repeated sites. The long span is an explicit existence bound, not a practical allocation on the current board.

All three costs are **globally minimal for a literal unit**. If F=(W−1)^r H with H(1)=1, then H(−1) is odd and 2^r ≤ |F(−1)| ≤ the number of flipped sites. This is the [parity evaluation bound](https://github.com/eliottcassidy2000/math/blob/2b52dbb219fcd881e9ac5e4ff7482166557025d0/research/gilbreath-odd-newton-payment-sharp-parity-support.md).

## The prescribed nonic chart gets a smaller full repair

Use the [published width-2^22 nonic replay](https://github.com/eliottcassidy2000/math/blob/be348a57eb43b5e26ac2ff9fc7783aa925ab4f72/research/gilbreath-four-hole-nonic-exact-onset-4194304.md). Just before its loop checking the grades of G, install the grade-five replacement below. This replaces the 184-flip unit at the two lowest scales by a 32-flip unit. The original exact refit, rounding, digit selection and direct polynomial check still run. For the same shape (1,16,384), first hole 387,072 and phase 32/64, reservation drops from **33,750 to 24,022** and actual repair toggles from **6,452 to 4,876**; the witness still has exactly 196,607 final reversals. If the grade-four unit is also replaced by A, reservation further drops to **23,062**, but actual toggles rise to **5,404**. Choose the former to minimize toggles and the latter to minimize reservation among these two variants. The unchanged verifier already checks original, not merely transformed, coefficients. Update its bottom expected counts and initial residual fingerprint as below.

```js
const sym=(adds,drops)=>[...adds.flatMap(v=>[[-v,1],[v,1]]),...drops.flatMap(v=>[[-v,-1],[v,-1]])];
const AA=sym([36,60,90,120],[43,67,77,123]);
const BB=sym([56,84,132,138],[47,101,115,145]);
const slid=(p,d,s=1)=>p.map(([j,e])=>[j+d,e*s]);
const F5=[...slid(AA,124),...slid(AA,123,-1)];
const F6=[...slid(BB,146),...slid(BB,145,-1),...slid(AA,145,-1),...slid(AA,144)];
const F7=[...F6.map(([j,e])=>[561389523-j,e]),...slid(F6,0,-1)];
for(const [r,points] of [[5,F5],[6,F6],[7,F7]]){
 if(new Set(points.map(([j])=>j)).size!==2**r)throw Error("reused address");
 for(let k=0;k<=r;k++){
  const tally=points.reduce((v,[j,e])=>v+BigInt(e)*ch(j,k),0n);
  if(tally!==BigInt(k===r))throw Error("wrong unit");
 }
}
G[5]=F5.map(([j,e])=>[BigInt(j),e]);
// Optional for the lower-reservation version:
// G[4]=slid(AA,123).map(([j,e])=>[BigInt(j),e]);
```

Grade-five-only initial residual: `0,1,-13671205,-321700041501,75930769686943228,14403238256580179121645`.

Replacing both grades' initial residual: `0,379,56348186,5319514474776,480841354818238002,42997322629708391921676`.

This improves a known exact nonic construction. It neither changes the already known onset nor claims a decic or consecutive-prime realization.
