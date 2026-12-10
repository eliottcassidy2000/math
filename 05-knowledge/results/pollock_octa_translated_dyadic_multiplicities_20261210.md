# Translated octahedral phases: split and overlapping dyadic laws

Let O(x)=(2x³+x)/3. For four fixed offsets δ_i, count origins c mod 2^k with Σ O(c+δ_i)≡N mod 2^k. This is the octahedral companion to [the four-tetrahedron phase law](pollock_four_translated_phase_multiplicity_law_20261210.md). The result is local; it supplies no new bound on positive-integer representation exceptions.

Two critical charts can be disjoint, or their outputs can overlay a regular background. For example:
* Offsets (0,0,1,1): eligible density tends to 1/48. Conditional multiplicity is 32 with probability 3/4, and 64·2^j with probability (3/16)4^(-j), j≥0. The unconditional second moment is 8k−32 for k≥7.
* Offsets (0,0,1,3): eligible density is exactly 1/16 at k≥4. The limiting conditional multiplicity is 8 with probability 23/24, 136 with probability 1/32, and 8+256·2^j with probability (1/128)4^(-j). The unconditional second moment is 16k−100 for k≥10.

Both have finite conditional means (48 and 16), but infinite limiting second moments. Odd numbers of translated octahedral slots have the opposite behavior: exactly one origin for every target and every k, since 3O(x)−3O(y) is (x−y) times an odd factor and the sum of an odd number of such factors is odd. The same odd-arity assertion holds for half-index tetrahedra O replaced by (4x³−x)/3.

## Setup

Count target n=3N instead of N, an invertible change mod 2^k. Set S=Σδ_i, Q=Σδ_i², and C=Σ(2δ_i³+δ_i). Then the origin map is

    F(c)=C+8c³+6Sc²+(6Q+4)c.

If S is odd then F=C+2G with G=4c³+3Sc²+(3Q+2)c; G≡0 mod 2 and G' is odd. Each parity chart maps uniformly onto 2Z_2 (substitute c=b+2y and divide the difference by 2). Thus F gives one eligible class mod 4 with multiplicity 4.

For S even write A=S/2, B=Q/2 and F=C+4H, with H=2c³+3Ac²+(3B+1)c. If A is odd and B even, H≡0 mod 2 and H' is odd, giving one class mod 8 with multiplicity 8. If A is odd and B≡3 mod 4, H'(b)/2 is odd for both parities b. The map (H(b+2y)−H(b))/4 has reduction y+y², and both of its parity charts are permutations after dividing the output by 2. This gives two disjoint eligible classes mod 32, each with multiplicity 16, since H(b)≡b mod 2. More generally, if A and B are both even, H itself is a dyadic permutation and F gives one mod-4 class with multiplicity 4.

In these claims the permutation check is elementary: each polynomial with reduction y+y² and odd formal derivative has constant even output modulo 2; on y=b+2z subtraction and division by 2 leaves a polynomial with odd linear coefficient and even higher coefficients.

## Disjoint critical outputs: A odd and B≡1 mod 4

This includes (0,0,1,1) and (0,0,1,5). Here H'/2=3c²+3Ac+(3B+1)/2 has a simple root r in each parity class. Write q_r=6r+3A, an odd unit. Split the class of r into r+4Z_2 and r+2+4Z_2. On the first,

    H(r+4y)=H(r)+16 q_r y² (1+8y/q_r).

Absorb the parenthesis by y↦y sqrt(1+8y/q_r), choosing the square root ≡1 mod 4. The change is an isometric bijection: differences of the chosen square roots have valuation at least 2+v_2(y−y'), by subtracting their squares and using that their sum has valuation 1. On the second chart, set b=r+2. The difference (H(b+4y)−H(b))/16 reduces to y+y², with odd formal derivative. Indeed H'(b) has valuation 2, since H'/2 has two roots of opposite parity and b−r has valuation 1. Hence the regular image in H is H(b)+32Z_2. It is disjoint from the square image because H(b)−H(r)≡4 mod 8; the two r branches are disjoint from each other because H preserves parity.

Thus n has two regular cosets mod 128 of multiplicity 32. Each critical branch occupies one coset mod 64 with variable density 16 times the density of a square; the scale and input mass are 64 and 1/4. On a square target of valuation 2j (odd part 1 mod 8), the square density is 2^(j+2), since the source mass 2^(-j−1) is distributed on a target set of mass 2^(-2j−3). Beyond these strata the square density is zero. This gives eligible density 2/128+2/(64·6)=1/48 and the first stated law.

## Overlapping critical outputs: A even, B odd, and ℓ≡5 mod 8

Put x=c+A/2 and ℓ=(3B+1)/2−3(A/2)². Completing the cube gives F=C'+8g(x), g=x³+ℓx and a constant C'. For (0,0,1,3), ℓ=5. The even x chart maps uniformly to 2Z_2 under g, because g(2y)/2=4y³+ℓy is a permutation. It supplies a baseline of 8 origins on n≡C' mod 16. Every odd x has even g(x), so all later contributions lie on this same baseline.

Since −ℓ/3≡1 mod 8, g' has two odd roots r and −r in Z_2, one in each odd mod-4 class. On x=r+8y,

    g(r+8y)=g(r)+64·3r y² (1+8y/(3r)),

so at n-level this has scale 512 times a unit square. On x=b+8y with b=r+4, g'(b)=3(b−r)(b+r) has valuation 3. The difference (g(b+8y)−g(b))/64 therefore reduces to y+y² with odd formal derivative and gives one regular image coset mod 128 in g, or mod 1024 in n. Within the odd inputs the two r charts are disjoint from each other in the output because g(r)=−2r³ and g(−r)=2r³ differ mod 8, and both charts around each r keep that same residue. Its square outputs are also disjoint from its regular outputs because g(r+4)−g(r)=16·3r+64 has valuation 4. They nevertheless all overlay the even-input baseline.

Each odd chart has mass 1/8. Thus on the two regular cosets the increment over baseline is 1024/8=128; on the two critical cosets it is (512/8)·2^(j+2)=256·2^j in square stratum j. Relative to the baseline set of measure 1/16, the regular proportion is 1/32 and the critical proportion in stratum j is (1/128)4^(-j). The remainder is 23/24, as stated. Other ℓ strata in the A even, B odd case are not classified here.

## Finite second moments and replay

Let R_l(z) be the number of square roots mod 2^l. For l≥1 its uniformly averaged squared count is exactly l. Indeed (x,y)↦(x−y,x+y) has fibers of size 2 above the pairs of equal parity; for l≥2 the even pairs give the condition 2^(l−2)∣uv after division by 2. For two independent uniform 2-adic integers, Pr(v_2(u)+v_2(v)≥d)=(d+2)/2^(d+1), by summing the geometric masses, which gives l after normalization. The identity for l=1 is direct. For the disjoint case the second moment is 2·32²/128 + 2·16²(k−6)/64. In the overlapping case write the count as the constant baseline 8 on its support plus increments of total average 1/2. Their square contributions yield

    8²/16 + 2·8·(1/2) + 2·128²/1024 + 2·64²(k−9)/512.

The conditional limits use the square strata of any fixed j and their geometric tail in the uniform target law; the finitely many unresolved high-valuation strata shrink to zero mass. These formulas illustrate why joint output charts matter: adding conditional laws as though their supports were disjoint would miss the cross term 2·8·(1/2).

~~~js
for(const [d,K,rate,constant] of [
  [[0,0,1,1],7,8,-32],
  [[0,0,1,5],7,8,-32],
  [[0,0,1,3],10,16,-100]
]){
  for(let k=K;k<=15;k++){
    const R=2**k, count=Array(R).fill(0);
    for(let c=0;c<R;c++){
      let n=0;
      for(const a of d){const v=(c+a)%R;n+=2*v**3+v;}
      count[n%R]++;
    }
    if(count.reduce((s,m)=>s+m*m,0)!==R*(rate*k+constant))
      throw Error([d,k,"second moment"].join(" "));
    if(K===10 && count.filter(Boolean).length!==R/16)
      throw Error([d,k,"eligible fraction"].join(" "));
  }
}
~~~
