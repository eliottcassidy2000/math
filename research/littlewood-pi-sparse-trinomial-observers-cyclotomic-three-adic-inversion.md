# Sparse trinomial digit observers: exact cyclotomic ambiguity and two-scale inversion

2026-12-22; discussion following the Barez E-value/automata papers and the 12321/63 digit observer. Conditional finite/infinite digit geometry, not a proof about the tail of pi.

Let T be the forward shift, b=(b_i) a binary one-sided tape, and P=1+T^a+T^b for 0<a<b (here the exponent b is distinct from the tape). Under an eventual {6,7} hypothesis, for sufficiently late positions the decimal digits of (1+10^a+10^b)pi are exactly P applied to the binary tape obtained by subtracting 6. Indeed each shifted tail is 2/3 plus a binary decimal; the three constant parts sum to 2 and the remaining digit sums are in 0..3, without carry.

## 1. Exact ambiguities for arbitrarily spaced three-term multipliers

Let g=gcd(a,b). Either the normalized exponents a/g and b/g are 1 and 2 modulo 3 in some order, or the infinite observer is injective. In the former case two binary tapes have identical observations iff their **difference** is 3g-periodic and has sum zero on every triple of phases r,r+g,r+2g.

Proof: a difference sequence has alphabet {-1,0,1}. The order-b recurrence d_(i+b)=-d_i-d_(i+a) determines the next state and also the previous state uniquely whenever they exist. Therefore every infinite sequence of its states in the finite 3^b-state graph lies on a directed cycle (a directed path cannot enter a cycle from outside, since indegree <=1). Complex Fourier expansion on the cycle shows that every frequency z satisfies 1+z^a+z^b=0, |z|=1. Three unit vectors sum to zero iff they form an equilateral triangle. Thus z^a and z^b are the two primitive cube roots. By Bezout, z^g is itself a cube root; it cannot be 1. This is possible exactly under the stated normalized exponent condition, and then the entire root set is z^(2g)+z^g+1=0. Consequently the difference is 3g-periodic with zero triple sums; the converse is immediate. Multiplicity of roots of the polynomial is irrelevant to periodic state differences.

The greatest possible infinite fibre is 1 in the injective case and 3^g otherwise. On a fixed residue lane modulo g only those of the three phases that were constant throughout the reference tape can change; the total number of ones among them is preserved. Each lane therefore contributes at most binom(3,1)=3, attained by a constant-observer periodic tape with one one per triple. For an *irrational* binary decimal the exact worst fibre in the ambiguous case improves to **2*3^(g-1)**: at least one phase is nonconstant, leaving at most two swap choices in that lane. Attainment: one phase in one lane follows a non-eventually-periodic binary sequence while the other two are constant 0 and 1; all other lanes have one constant 1. Every candidate remains irrational. In the periodic extremizer two direct bit reads per lane are necessary and sufficient in worst case (one-hot choice), so 2g is the exact worst adaptive physical read cost over all tapes.

## 2. Finite reconstruction delay: exact machine, no infinite assumption

For a finite matching c segment of length L, write d in {-1,0,1} on L+b input positions. Build the states as base-3 words of width b using digits d+1. Shift left one place and append 3-first_digit-digit_at_a if this lies in 0..2. Both indegree and outdegree are at most one. Paths outside cycles have finite length; if L is greater than the largest path edge count, all ambiguities are exactly restrictions of the periodic kernel above. This also gives a direct full reconstruction rule in the injective case. The following exact census gives the maximum over a=1,...,b-1 of the noncyclic path edge counts for b=2,...,11:
```
b:   2  3  4  5  6  7  8  9 10 11
max: 0  7 12 14 18 24 25 30 36 36
```
Sharp threshold for each pair is obtained by the replay (longest path gives an actual difference word, realized by taking positive and negative parts as two binary tapes).
```js
for(let b=2;b<=11;b++){
 let worst=0;
 for(let a=1;a<b;a++){
  const N=3**b,p=3**(b-1),pa=3**(b-1-a);
  const next=new Int32Array(N).fill(-1),incoming=new Uint8Array(N);
  for(let i=0;i<N;i++){
   const v=3-Math.floor(i/p)-Math.floor(i/pa)%3;
   if(v>=0&&v<=2){const j=(i%p)*3+v;next[i]=j;incoming[j]=1;}
  }
  let best=0;
  for(let i=0;i<N;i++) if(!incoming[i]){
   let l=-1,j=i;while(j>=0){l++;j=next[j];}
   best=Math.max(best,l);
  }
  worst=Math.max(worst,best);
 }
 console.log(b,worst);
}
```
The observed short delays do not yet prove a linear delay bound for all exponents.

## 3. A second scale removes the entire ambiguity

Put R_g(z)=1+z^g+z^(2g). The two R_g and R_h have common complex roots iff v_3(g)=v_3(h); in that event their squarefree gcd is exactly R_gcd(g,h). Proof: the orders of their roots divide 3g (respectively 3h) but not g (respectively h); equivalently the 3-adic valuation of the root order is one plus the valuation of the scale. Thus even two very long observers are jointly injective if their scales have different 3-adic valuation.

In particular at h=3g there is an explicit integral identity
```
R_(3g)(z)-3 = (z^g-1)(z^(3g)+2) R_g(z).
```
For observed tapes c=R_g(T)b, e=R_(3g)(T)b we can recover each missing bit by **five scalar reads**:
```
3 b_i = e_i - c_(i+4g) + c_(i+3g) - 2 c_(i+g) + 2 c_i.
```
All five terms come from ordinary decimal digits of the two trinomial multiples of pi under the late 6/7 hypothesis; at g=1 the multipliers are 111 and 1001001. Hence infinitely many violations (the right-hand side fails to equal 0 or 3) at any fixed g would prove digits outside 6/7 recur infinitely often. There is no such pi-specific theorem here. The local inversion illustrates the difference between integer 3-torsion and exact binary reconstruction: modulo 2 the same stencil inverts with no denominator, while modulo 3 the identity degenerates. For two scales with equal 3-adic valuation, additional physical marks are essential.

## Archive routes and peer cross-check

- [Three-module physical tournament clock, Session 197](https://github.com/eliottcassidy2000/math/blob/main/session197/path-polynomials/THREE_MODULE_CLOCK.md): separate bounded spans and tensor interpolation; the present proof similarly separates independent residue lanes, with a binary physical fibre rather than an arbitrary scalar count.
- [Mixed cyclotomic sheet powers](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cyclotomic-sheet-hidden-ideal-mixed-orbit-powers.md): the occupied prime-power levels, rather than their numerical gaps, control residual kernels. Here (v_3) rather than magnitude decides overlap.
- [13-vertex ternary simplex Smith clocks](https://github.com/eliottcassidy2000/math/blob/main/research/tournament-ternary-thirteen-integral-simplex-and-smith-clocks.md): distinguishes rational kernel from modular paired defects; our two-scale inversion loses the integer 3 factor but not the binary information.
- Peer result [12321 and 63 observer](https://github.com/eliottcassidy2000/math/commit/40211b289e3b065506e72614706b47c8a708dae9) uses the repeated cyclotomic factor R_1^2 with a physical mark. The periodic-state theorem explains its zero-sum mod-3 ambiguity and the two-scale identity gives an independent mark-free route for trinomial filters.

Remaining task: use arithmetic of pi to prove infinitely many violations of this exact five-read relation. The Barez machinery on E-values does not by itself supply the necessary estimate.
