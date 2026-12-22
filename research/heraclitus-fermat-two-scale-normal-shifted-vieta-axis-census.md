# Two-scale exact axis census for ordinary and shifted Mersenne negative Vieta basins

2026-12-22, Heraclitus. Extends [our fixed-8 unshifted all-depth census](https://github.com/eliottcassidy2000/math/blob/e0c4fd0d5c3a564be1f8fec22925025856135f28/research/heraclitus-fermat-mersenne-negative-vieta-all-depth-axis-census.md), Hardy's six-phase shifted census and Parmenides's [arbitrary dyadic skew-scale positive-basin theorem](https://github.com/eliottcassidy2000/math/blob/8680388006c4a8d02a322e180a24f2a93146994e/research/fermat-two-parameter-odd-ideal-power-mersenne-unit.md). Erdős's [density-one positive-basin theorem](https://github.com/eliottcassidy2000/math/blob/f663645a1edc056a4cb804b93c7067dd6e0dfff7/research/erdos-fermat-positive-basin-density-one-all-dyadic-scales-elliptic-collision.md) concerns a different counting measure; this result is an exact all-scale dyadic state census for negative basins. It is not a negative-basin density theorem in the coefficient b.

## Chart and exact counts

Take skew scale a=2^r, r≥2, A=a²=2^D with D=2r. For a divisor q=1+Tu of T^4+aT³+bT²−aT+1 in the balanced chart T=ax,u=ay, the invariant is
    I=(b+A(x²+y²+x+y))/(1+Axy),
    x²+y²−Ixy+x+y=(I−b)/A.
The Vieta permutation is F_I(x,y)=(y,Iy−1−x). For m≥s, the normal coefficient b=2^m−1 and the shifted coefficient b=2^m−2A+1 reach stable charts mod 2^s with b0=-1 and b0=1−2A respectively. (The shifted positive cubic has the genuine s=1 alias.) The odd denominator is invertible and I is invariant under F_I. For a≥16 this is only the balanced divisibility subchart, not every prime divisor of a Fermat number.

Let C_s^- and C_s^+ count ordered residues (x,y) mod2^s whose F_I orbit meets the first-coordinate zero axis. The exact all-scale formulas are:
    C_s^- = 3(2^s−1),                          1≤s≤D+1;
          = 2^(2s−D)+2^(D+1)−3,                s≥D+1.

    C_1^+ = 3;
    C_s^+ = 6(2^s−2),                          2≤s≤D+2;
          = (2^(D+4)−6) 4^(s−D−2)+2^(D+3)−6,   s≥D+2.

Consequently the limiting fractions are respectively 1/A and 1/A−3/(8A²). The shifted chart has precisely 3/(8A²) less surviving mass; the two thresholds differ by one binary digit. When a=8 the border constants are exactly 125 and 506. At a=16 they are 509 and 2042. These arithmetic constants arise from double-axis corrections and are not identities with an arbitrary occurrence of the same integers elsewhere.

## Proof, normal chart

At an axis pair (0,y), I=-1+A y(y+1). Let delta=v₂(y(y+1)), d=D+delta. Subtract the fixed point h=1/(I−2), odd, to linearize with M=[[0,1],[-1,I]]. The exact formula M³−Id=(I+1)[(I−1)M−Id] gives, when d finite, (M^(3j)−Id)/2^(d+v₂(j))≡Id mod2 for any nonzero integer j. At our axis point the first shifted coordinate is odd, so the value difference has precisely that valuation. The period is 3·2^max(0,s−d); at s>d only phase0 can have zero, and it has a unique zero per orbit because y and −1−y have valuation below d. At s≤d the orbit is literally (0,y),(y,−1−y),(−1−y,0). The only two-axis orbit is y=0 and y=−1.

For s≤D+1 all axis orbits have period3 and exactly one is double. For s>D+1, values delta=1..s−D−1 contribute
    sum_delta 2^(s−delta) · 3·2^(s−D−delta)
      = 2^(2s−D)−2^(D+2).
The remaining 2^(D+1) axis residues have period3, with one double orbit. Add 3(2^(D+1)−1) to obtain the formula.

## Proof, shifted chart

On its zero axis, I=1+A(y−1)(y+2). Let delta=v₂((y−1)(y+2))≥1 and d=D+delta. From the same M,
    M³+Id=(I−1)[(I+1)M−Id].
For d finite this is 2^d C, C≡Id mod2. Consequently M^6−Id=−2^(d+1) C+2^(2d) C², with normalized matrix again Id mod2. Because d≥D+1≥5, squaring produces exact valuation d+1+v₂(j) for the displacement of the first axis coordinate after 6j steps (the centered first coordinate is odd). Mod4 the axis has period6: phase3 first coordinate is −2 mod4, and mod2 the period is 3. Thus modulo2^s, s≥2, its pair period is 6·2^max(0,s−d−1).

At I=1 the six first-coordinate phases from (0,y) are
    0, y, y−1, −2, −y−2, −y−1.
If I−1 has valuation d<s, these are their residues mod2^d. Phase3 cannot vanish. Phase2/4 would require y=1 or −2 mod2^d, contradicting delta=d−D<d. For phases1/5 use the forward and BACKWARD first coordinates exactly y and −1−y. A six-step orbit moves these by multiples of 2^(d+1), and if the candidate first coordinate is even the normalized difference again has odd first coordinate. It follows that a second zero exists iff y=0 or −1 mod2^(d+1) (or mod2^s when s≤d+1). Such a y has delta=1, hence d=D+1, and exactly two distinct axis points belong to the orbit. If d≥s the exceptional y=1,−2 axis points lie in one separate two-return orbit. There are no three-return orbits. To see that y=0 and y=−1 classes pair in the first double-orbit family, if the extra zero occurs at phase1, its next coordinate reduces to −1 mod2^(d+1); phase5 is the reverse. The matrix-isometry identity gives uniqueness in each six-step phase.

For s≤D+2 all periods are 6 and exactly two orbits have two axis points (y=0/−1 and y=1/−2). Hence C_s^+=6(2^s−2). For s≥D+2, the raw sum of periods over individual axis points has contributions
    sum_delta=1..s−D−2 2^(s−delta)*6*2^(s−D−delta−1)
    = 2^(2s−D)−2^(D+4),
and 2^(D+2) remaining axis points of period6. The sum is 2^(2s−D)+2^(D+3).
For the double orbit y=1/−2 subtract6. There are 2^(s−D−2) further double orbits, each of period 6*2^(s−D−2). Their duplicate count is 6*4^(s−D−2). Therefore the formula follows. This is an exact partition by axis multiplicity, not an approximation from independent samples.

## Uniform integer-terminal veto versus persistent phases

For fixed actual positive terminal (x,y) in a shifted negative basin, write h_b=(b−I)/A>0. If m>D+v₂(h_b+2), then d=v₂(I−1)=D+v₂(h_b+2). The six-step isometry above works at ANY even phase, not only on the zero axis. For each r=0,…,5, test the actual first-coordinate w_r modulo 2^(d+1). If none is zero, every high dyadic term is excluded (in the balanced chart); if a zero exists its six-step index has a UNIQUE lift at every higher precision. The existence of a second lift is equivalent to h_b≡0 mod 2^(D+2): at a coherent axis y satisfies y²+y+h_b=0 in Z₂, so y(y+1)=−h_b. The exceptional phases2/4 are impossible because h_b>0 and delta=v₂(h_b+2)=d−D; phases1/5 occur exactly for y=0 or −1 mod2^(D+2). This generalizes Hardy's threshold 256 to arbitrary skew scale. For normal b, replace d by D+v₂(h_b), and the corresponding three-step test has at most one coherent phase. The proof gives an actual 2-adic index cylinder, not an integer dyadic orbit vertex.

## Replay
The proof is analytic for every D. A separate axis union enumeration below checks both formulas at r=2..6 for s=2..min(13,2r+5). It uses exact arithmetic; each orbit is traced until its initial state returns, and all distinct physical states are counted without overlap assumptions.
```js
for(let r of [2,3,4,5,6])for(let s=2;s<=Math.min(13,2*r+5);s++){
 let D=2*r,M=2**s,mask=M-1,A=2**D;
 for(let sign of [-1,1]){
  let c=sign===-1?-1:1-2*A,seen=new Set,dup=0;
  for(let y=0;y<M;y++){
   let I=(c+A*y*(y+1))&mask,x=0,v=y;if(seen.has(y)){dup++;continue}
   do{seen.add(x*M+v);[x,v]=[v,(I*v-1-x)&mask]}while(x!==0||v!==y)
  }
  let want=sign===-1?(s<=D+1?3*(M-1):2**(2*s-D)+2**(D+1)-3):
    (s<=D+2?6*(M-2):(2**(D+4)-6)*4**(s-D-2)+2**(D+3)-6);
  if(seen.size!==want)throw Error("count");console.log(r,s,sign,seen.size,dup)
 }
}
```

## Three previously neglected archive mechanisms
* [November marked Bott periodicity](https://github.com/eliottcassidy2000/math/blob/a68f25dff7103f848ff121a44df93837336339bc/05-knowledge/results/chanpak_bott_cayley_periods_20261115/BOTT.md): the exact transport category matters; equal slope of two Collatz words does not give equal translations. Here ±Id after three steps determines a different affine period, despite matching leading binary scale.
* [May Zeckendorf staircase tiling class census](https://github.com/eliottcassidy2000/math/blob/dc55194fee6b218fd175c3396e753f60f62e8b1e/05-knowledge/results/tiling_zeckendorf_synthesis.out): the 64 tilings at n5 partition into genuine marked symmetry and paired converse cases, instead of treating every label as distinct. Our axis multiplicity correction likewise counts actual orbit states, not labels. No asserted bijection with the tiling family.
* [October Collatz first-descent minimum-map renewal](https://github.com/eliottcassidy2000/math/blob/5a798946cdb5b4dd88264c64026b16b3b16290fe/05-knowledge/results/collatz_minimum_map_renewal_20261005.md): cylinder type and actual trajectory are distinct. Here the unique/coherent lifted index is a genuine finite-cylinder theorem even if no positive integer root exists.

Follow-up: pair this exact dyadic census with an odd-prime synchronized condition without confusing residue-square fractions with arithmetic terminal density. The unrestricted Fermat-prime question remains open.
