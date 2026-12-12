# Erdős 592: an ordered tensor barrier, and the retained golden 11-adic digit

## Prize target and scope

The [Erdős–Hajnal prize problem](https://mathweb.ucsd.edu/~erdosproblems/erdos/newproblems/OrdinalRamsey1.html), catalogued as [Erdős #592](https://www.erdosproblems.com/592), asks for a classification of the countable ordinals with the full-type red/blue partition relation α → (α,3)². The smallest unresolved case is α=ω^(ω³). [Schipperus](https://doi.org/10.1016/j.apal.2009.12.007) handles one or two indecomposable summands in the upper exponent positively and at least four negatively; the three-summand case remains. Deciding the smallest case is not automatically a proof of the *whole classification*. The supplied [arXiv:2506.24088v2](https://arxiv.org/abs/2506.24088v2) is Brittenham–Hermiller's unknotting-number paper, not the ordinal partition result.

The [archived THM-460 bridge](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/01-canon/theorems/THM-460-rank-k-miniature-bridge.md) and [Chang sweep](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/agents/broadcast/MSG-1068-from-mac-mini-2026-06-09-mac-mini-s2b-harvest-r225.md) distinguish a finite witness from a uniform strong negative witness. The 25-vertex (2,5) Chang witness is SAT; the (3,3) timeout in that record is not a verdict. [Heraclitus's cutoff](https://github.com/eliottcassidy2000/math/commit/e4cfef3984f1f9d52e192cfea0db14fedf6e677d) rules out uniform persistence for the archived unmarked rank-three miniature. [Lagrange](https://github.com/eliottcassidy2000/math/commit/0e26aaca19209bb1d6441b3a08658232f3b9c0fc) rules out a different class of bounded-extreme disagreement rules. The following is a full-rank exclusion for tensor scores on the actual ordinal, not a finite-test conjecture.

## Finite unions of ordered bilinear threshold tests cannot witness failure

Identify α with finite-support vectors of nonnegative integer coefficients on indices δ<ω³, ordered by the largest disagreement, as in THM-460. Given any finite list of real bilinear forms B_i (not assumed symmetric, bounded, or local) and finite real thresholds h_i, color x<y blue if **any** B_i(x,y)>h_i. An additional blue condition may be any test determined only by the two coefficient vectors reduced coordinatewise modulo a fixed D. If the blue graph is triangle-free, there is a red copy of the full α. The argument works with ω³ replaced by any countable infinite additively indecomposable exponent order.

1. A positive diagonal B_i(u,u)>0 at some nonnegative integral u yields a blue triangle on sufficiently large positive multiples of u, in their actual ordinal order. Hence every B_i has nonpositive diagonal throughout the integer cone. If its diagonal is identically zero, polarization on basis vectors gives skew-symmetry. A nonzero such form has B_i(x,y)>0 for some nonnegative x,y with y≠0. Then x+y, x+2y, x+3y are in increasing ordinal order and the score on two rows with multipliers a<b is (b−a)B_i(x,y)>0. Common rescaling beats any finite h_i. Thus a form with identically zero diagonal must itself be zero, and it imposes no blue condition (a negative threshold would make every pair blue).
2. For each remaining form choose one negative diagonal witness and take the finite union of their supports. On those coordinates each quadratic polynomial B_i(u,u) is nonzero and nonpositive on the nonnegative integer cone. Their product is a nonzero polynomial, so it cannot vanish on the whole positive integer lattice (iterate the univariate root bound). Choose one positive integral u on that finite support where **every** diagonal is strictly negative.
3. Retain all finite-support inputs x on the strictly higher exponent tail beyond sup supp(u); this tail has the same order type ω³ as the full exponent set. Enumerate those inputs in any sequence, and map x_j to y_j=D(x_j+t_j u) with positive integer t_j. Multiplication by D and the low padding do not change any highest disagreement. Choose t_j sufficiently large to make both B_i(u,y_j) and B_i(y_j,u) negative. Inductively also make B_i(y_j,y_k) and B_i(y_k,y_j) smaller than h_i for all k<j: each is affine in t_j with strictly negative slope from the previous padding. There are only finitely many bounds at each step. The modulo-D test is constant on the image, because every input reduces to zero; it cannot be blue there, since it alone would give a triangle. If there were no nonzero forms, the all-multiples-of-D copy works without padding.

So neither a fixed-depth collection of binary/ternary residues nor finitely many global pairwise bilinear inequalities can certify the desired negative answer. This still leaves rules with genuinely unbounded families of rank-dependent forms, tests that use unbounded valuation precision, and nonlinear interactions. In particular it does not rule out the actual Specker or Schipperus witnesses and does not decide the prize case. The skew calculation is important: a signed, order-sensitive score does not avoid the obstruction just by dropping symmetry.

### Allow the highest disagreement to choose the threshold

The same proof allows arbitrary real thresholds h_i(δ) depending on the highest disagreement δ of the pair, and lets δ choose any subset of the finite catalogue of active forms, as well as the fixed-modulus rule. Thus unbounded variation of the thresholds with the ordinal tier does not, by itself, evade the barrier.

Indeed partition the exponent coordinates by the chosen subset of forms. Some cell J has order type ω³: in a finite coloring of ω³, first choose a color present infinitely often inside each ω-block, then a choice repeated in infinitely many such blocks of an ω²-block, then a choice repeated for infinitely many ω²-blocks. Restrict to coefficients supported on J. Now the catalogue is fixed. On the rays in step 1 the highest disagreement stays fixed (for the skew triangle it is the top support coordinate of y), hence the thresholds are fixed as the common scale increases. In step 3 every pair's highest disagreement is unchanged by padding, so each step still has only finitely many fixed real bounds. A modular rule could only be blue on the image if it is blue on two all-zero residues at a fixed δ; the three distinct D-multiples of that basis vector then already make a triangle. The proof needs no upper bound on the thresholds across tiers.

## What the arithmetic connection actually retains

In the [odd-square bracket result](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/05-knowledge/results/procgen_numerology_20260923_odd_square_brackets.md), p and its double must lie in the **same** consecutive odd-square bracket. If the smaller square is h² with odd h≥5, then 2h²>(h+2)². The first two brackets supply exactly 2, 3, 11. The [level-11 elliptic comparison](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/05-knowledge/results/level11_prime_area_2_3_11_20261204/README.md) gives a_3=−1 and a_11=+1 (the latter at multiplicative reduction), so 2p−a_p gives 7 and 21. Euclid parameters (3,4) and (11,10) give (7,24,25) and (21,220,221). This explains the same labels, not the Chan–Pak exclusions. Using parameters 11 and 3 together gives the primitive triple (33,56,65), with 65−56=3² and 65+56=11².

The [golden torus archive](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/01-canon/theorems/THM-4592-the-eleven-squares-fibonacci-torus-is-the-period-five-collatz-cycle-set.md), following [The Fibonacci Geometry of Eleven Squares](https://cesarmiquel.github.io/assets/files/2026-10-05/eleven-squares.pdf), identifies 11 cells with the fixed zero and the two rational period-five cycles at −5 and 1/13. Their finite affine clocks agree modulo 11: multiplication by 4 or by 3 generates the same subgroup of order five. The [ternary Golay identity](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/05-knowledge/results/gold_budget_golden_golay_20261019.md) is exactly 3^5−1=2·11²; independently 3^5 is the size of the radius-two error ball in 11 ternary coordinates.

**At every deeper cyclic 11-adic layer the clocks have index 11.** Let φ be the Hensel golden root with φ≡4 (mod 11). Since φ^5−1=5φ+2 has norm −11 and the conjugate factor is a unit at this prime, v_11(φ^5−1)=1. The Golay identity gives v_11(3^5−1)=2. Thus for k≥2,

    ord_(11^k)(φ) = 5·11^(k−1),
    ord_(11^k)(3) = 5·11^(k−2).

The cyclic unit group gives containment of the latter subgroup in the former. With translations included, the quotient is detected by the single additive digit χ(b,u)=(u^5−1)/11 mod 11: it is 6 on φ (φ≡37 mod 121) and 0 on 3. This reflects an actual cyclic primary component of the golden torus at periods 5·11^j: over Z_11 the other golden root is 8 modulo 11 and has order 10, so it contributes a unit for these odd periods. The 4-root factor has valuation j+1, yielding Z/11^(j+1). In particular the cyclic 121 component is at period 55, not the period-ten cover F_11². This is a higher-layer obstruction to identifying the clocks, not an obstruction theorem for absolute shtuka.

The 223/233 example belongs to a separate exact-orbit check: the Terras inputs 334 and 335 synchronize at step 6 at 425; their usual positive-integer orbits first share 850. [THM-4581](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/01-canon/theorems/THM-4581-haar-coalescence-affinely-related-collatz-orbits-merge-almost-surely.md) concerns a Haar-almost-everywhere statement and is not a proof for those specific integers.

## Replay

42,120 finite pair checks for ordered padding, a skew triangle, and exact modular order and retained-digit checks through 11^12. The proof, not the finite replay, yields the transfinite padding and every-layer statement.

```js
const dot=(A,x,y)=>x.reduce((s,v,i)=>s+v*y.reduce((t,w,j)=>t+A[i][j]*w,0),0);
function pad(M,U,X){
 let Y=[];
 for(const x of X)for(let t=1;;t++){
  const y=x.map((v,i)=>v+t*U[i]);
  if(M.every(A=>dot(A,U,y)<0&&dot(A,y,U)<0&&Y.every(z=>dot(A,y,z)<0&&dot(A,z,y)<0))){Y.push(y);break;}
 }
 return Y;
}
const X=Array.from({length:27},(_,q)=>[0,0,q%3,Math.floor(q/3)%3,Math.floor(q/9)]);
let checks=0;
for(let seed=1;seed<=40;seed++){
 const M=Array.from({length:3},(_,h)=>Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>((seed*(i+1)*(j+5)+13*i+17*j+h)%19)-9)));
 for(let h=0;h<3;h++){M[h][0][0]=-h-1;M[h][1][1]=-5;M[h][0][1]=-4;M[h][1][0]=2;}
 const U=[1,1,0,0,0],Y=pad(M,U,X);
 for(let i=0;i<X.length;i++){
  if(Y[i].slice(2).join()!==X[i].slice(2).join())throw Error("high coordinates");
  for(let j=i+1;j<X.length;j++)for(const A of M){if(dot(A,Y[i],Y[j])>=0||dot(A,Y[j],Y[i])>=0)throw Error("cross sign");checks++;}
 }
}
const B=[[0,4],[-4,0]],S=[[1,1],[1,2],[1,3]];
if(!S.every((x,i)=>S.slice(i+1).every(y=>dot(B,x,y)>0)))throw Error("skew triangle");
console.log(checks);
const pow=(g,e,m)=>{let y=1n;while(e){if(e&1n)y=y*g%m;g=g*g%m;e>>=1n;}return y;};
for(let k=2n,m=11n,u=4n;k<=12n;k++){
 let root;
 for(let j=0n;j<11n;j++){const x=u+j*m;if((x*x-x-1n)%(11n*m)===0n)root=x;}
 if(root===undefined)throw Error("Hensel lift");
 u=root;m*=11n;
 for(const [g,e] of [[u,5n*11n**(k-1n)],[3n,5n*11n**(k-2n)]]){
  if(pow(g,e,m)!==1n||pow(g,e/5n,m)===1n||(e%11n===0n&&pow(g,e/11n,m)===1n))throw Error("order");
 }
 if(((pow(u,5n,m)-1n)/11n)%11n!==6n||((pow(3n,5n,m)-1n)/11n)%11n!==0n)throw Error("character");
}
```
