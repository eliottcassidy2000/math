# Sierpiński's nine-phase mark: what reflection loses, and what a second lane restores

Start from the archived [Selfridge width-36 Rule 90 clock](sierpinski_78557_rule90_width36_clock_20261213.md), [its reversible seed sidecar](petersen_physical_cycles_pollock_ternary_and_rule90_loss_20261213.md), and the older [tree of triangles](../05-knowledge/results/honeycomb_gap_aliquot_20261102/README.md). The extension below separates three distinct carriers: a triangle count in the *Angry Bird* manuscript, a reflection-symmetric cellular clock, and the marked prime-cover certificate of 78,557.

## 1. The Angry Bird dimensions have exact 2-adic period six

The [manuscript's Hilbert series](https://hexagonmath.org/pdf/2612.03566v1) is G(t)=1/(1−t²C(t+t²)), with C the Catalan series. The following is a theorem about the displayed formal series, not an independent verification of the categorical construction.

Set F=(t+t²) C(t+t²) and H=F−t. The Catalan equation gives F=t+t²+F² and H=2t²+2tH+H². Rationalizing the denominator gives
$$
G(t)=(1+tF(t))/(1+t³).
$$
Indeed (1+t−tF)(1+tF)=(1+t)(1+t³). Modulo 2 the identity zC(z)=Σ_{j≥0}z^(2^j) gives F=t by binary telescoping: every interior power of two appears twice on substituting z=t+t². This is the literal Pascal/Sierpiński cancellation rather than a numerical echo. The resulting parity repeats 1,0,1.

At every higher 2-adic precision the least eventual period is **exactly six**, not an unbounded sequence of doubled periods. The integer identity
$$
H=\sum_{j\ge1}2^j C_{j-1}t^{2j}(1-2t)^{-(2j-1)}
$$
follows by solving the quadratic for the zero-constant-term branch. The contribution at degree 2j+ℓ is divisible by 2^(j+ℓ); thus modulo 2^k, deg H≤2(k−1). The numerator 1+tF is a finite polynomial modulo 2^k; beyond it the factor 1+t³ makes the coefficients **antiperiodic** under a three-step shift. Mod 4 the repeating six-block from positive multiples of six is 3,0,1,1,0,3, so no shorter eventual period works at any k≥2. The preperiod is at most 2k−3 for k≥2. It is exactly 2k−3 whenever k−1 is a power of two: at degree 2(k−1), the only possibly surviving term is 2^(k−1)C_(k−2), nonzero by Catalan parity. Multiplying G by 1−t⁶ gives a last nonzero coefficient at deg H+4, which proves the exact preperiod in those cases.

There are also literal 2-adic limits along the six residue classes. Reduce 1+tF in Z₂[t]/(1+t³), which is well-defined by the coefficient bound. At t=−1, F=1; at a root of t²−t+1, F=2−t (both are the unique solutions with residue t mod 2, since the derivative 2F−1 is a unit). The remainder is (5+4t−t²)/3. Thus along a class n mod 6 the limiting value is (−1)^floor(n/3) times 5/3, 4/3, or −1/3 according as n mod 3 is 0, 1, or 2. The six clock supplies only one factor of three, not the nine-phase Selfridge register.

## 2. No one-lane reflection-symmetric binary rule yields nine-phase motion

Put h=2^s, n=9h and S=one-cell shift. Any additive binary one-lane cellular rule commuting with reflection is multiplication by a Laurent polynomial a with a(x)=a(x⁻¹) on the ring. At a ninth root x!=1, x^8=x⁻¹, so a(x)^8=a(x). Thus each nonzero residual value has order dividing seven (or one), even for arbitrary neighborhood radius. At x=1 any nonzero value is 1. In the thickening of each factor to multiplicity h, a unit's extra period divides h by iterated squaring, and a nonunit eventually vanishes. Every eventual period divides 7h. This strengthens the archived obstruction from Rule 90 alone to **every** additive scalar reflection-symmetric rule at these widths. No time-independent observer of its late trajectory can produce a word of least period 36 at width 36.

## 3. Two symmetric lanes suffice, with the orientation in the seed

Set T=S+S⁻¹, and update (a,b)↦(b,a+Tb) on the same ring. This is a radius-one, reflection-symmetric, reversible local rule. The two tracks remember the old value instead of throwing it away. The subspace (a,Sa) is invariant and advances exactly by S:
$$
(a,Sa)\longmapsto(Sa,a+(S+S^{-1})Sa)=(Sa,S²a).
$$
Therefore **each prescribed 36-periodic binary word** can be read at one named cell. Initialize a with the reversed spatial list of the word's values. For all seven Selfridge prime channels simultaneously, use this same two-lane rule componentwise on their seven-bit marks. The replay checks the 252 named exponent/prime bits against 78557·2^j+1. In this per-binary-channel model, two lanes are necessary under reflection symmetry of the local rule and sufficient. It does not claim two single bits can emit all seven simultaneous outputs.

The factorization Y²+(x+x⁻¹)Y+1=(Y+x)(Y+x⁻¹) explains the mechanism: the local symmetric coefficient at a primitive ninth root lies in F₈, but the oriented modes x and x⁻¹ lie in its quadratic extension F₆₄. This is a concrete toy parallel to [Ye's polynomial local-to-global recombination](https://github.com/xuda-ye-math/Polynomial-Integer-Factor), not a transfer of its complexity theorem. The local rule supports both orientations, and the seed (a,Sa) selects one. This also mirrors [Ye's invariant labeling idea](https://github.com/xuda-ye-math/Graph-Linear) only at the level of keeping enough information to recover labels; no random-graph independence assumption is imported.

For completeness, on the whole two-lane state space the order is n for h≥2, and 18 for h=1. On all components away from x=1 the two modes differ by the unit x+x⁻¹, so the rule is diagonalizable over that local factor and the order divides n. At x=1, M²−I has entries divisible by (x+1)², hence M^h=I on the h-thick block when h≥2. For h=1 that block is the nonidentity swap. The shift subspace supplies exact period n, and the extra swap doubles it only for h=1.

A seed invariant under spatial reflection cannot realize arbitrary words at the fixed origin. For all reflection-invariant periodic a, (Ta)_0= a_1+a_(-1)=0; both tracks stay reflection-invariant and their origin readouts simply alternate. The symmetry breaking is supplied by the marked data, not secretly by the update.

## Replay

~~~js
function cycles(n){
 const m=(1n<<BigInt(n))-1n,h=BigInt(n-1);
 const S=a=>((a<<1n)&m)|(a>>h);
 const R=a=>(a>>1n)|((a&1n)<<h);
 const M=([a,b])=>[b,a^S(b)^R(b)];
 let a=[1n,0n], k=0;
 do{a=M(a);k++;if(k>2*n)throw Error('never closed');}while(a[0]!==1n||a[1]!==0n);
 return k;
}
for(let s=0;s<=6;s++){
 const n=9*2**s;
 if(cycles(n)!==(s===0?18:n))throw Error('clock');
}
const prime=[[3,2,0],[5,4,1],[7,3,1],[13,12,11],[19,18,15],[37,36,27],[73,9,3]];
for(const [p,d,r] of prime){
 let v=0n;for(let j=0;j<36;j++)if(j%d===r)v|=1n<<BigInt((36-j)%36);
 const m=(1n<<36n)-1n, S=a=>((a<<1n)&m)|(a>>35n), R=a=>(a>>1n)|((a&1n)<<35n);
 let a=v,b=S(v);
 for(let j=0;j<36;j++){
   const hit=(78557n*2n**BigInt(j)+1n)%BigInt(p)===0n;
   if(Boolean(a&1n)!==hit)throw Error('phase '+[p,j]);
   [a,b]=[b,a^S(b)^R(b)];
 }
}

~~~

This represents an existing Sierpiński number certificate faithfully. It gives no minimum-multiplier proof and does not certify a prime term for a smaller candidate.
