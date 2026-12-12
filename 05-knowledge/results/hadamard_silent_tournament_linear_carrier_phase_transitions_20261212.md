# Two phase transitions for linear-size silent rewrites

This continues [Euler's linear lower tail](https://github.com/eliottcassidy2000/math/commit/7c65b609a5d3be3a12924c48851d9bb7e8ed6273) above the means of its winning carriers. In a fair labeled tournament a mask of size k is silent if its reversal preserves the isomorphism class. Write alpha=lim k/n and restrict to a given parity of k. There are exact exponential rate transitions:

- For **odd k**, between densities 1 and 2, the winning permutation carrier switches from a single transposition to a **4-cycle** at alpha_o = 1.4922612102... .
- For **even k**, between densities 3/2 and 2, it switches from a single 3-cycle to **two disjoint transpositions** at alpha_e = 1.6843235948... .

These are switches between relabeling types, not the sublinear mixture of mask counts. Away from each threshold, conditioning on a silent mask leaves only the winning type, with probability tending to one exponentially. At the transition the theorem gives the rate but does not resolve the polynomial factors or conditional mixture.

## Cycle-rate dictionary

A fixed outsider sends independent fair binary incidences to each moved vertex. Along a vertex cycle of length a, the number of changed incidences is an even Binomial(a,1/2) conditioned to be even, with probability generating polynomial
```
P_a(z)=((1+z)/2)^a + ((1−z)/2)^a .
```
Different moved vertex cycles and different outside vertices are independent. The internal comparisons contribute only a bounded shift for fixed support and lock the mask parity to the parity of the number of even vertex cycles. The latter fact follows from the signed antipodal pair-orbit in each even vertex cycle. For a fixed collection of cycle lengths L with compatible parity and alpha in the open support of the outside distribution, the probability of k changes has logarithmic rate
```
I_L(alpha)=sup_(z>0) [ alpha log z − log product_(a in L) P_a(z) ].
```
This is the usual exponential tilt of a finite lattice law. For the lower bound tilt to mean k/(n−s) after fixing an attainable internal shift of the correct parity. The outside support has span two for the carriers here, so the local central limit theorem gives a subexponential (indeed order n^−1/2) penalty. A union over labelings of a bounded support changes no exponential rate; taking one fixed permutation yields a matching lower bound on the optimized event.

Large support cannot compete at fixed alpha. With s vertices moved, there are at most n^s permutations and at most binom(sn,k) masks. The orbit deficit is at least s(2n−s−2)/4 for s≥8. For k≤C n the logarithm of the mask factor is O_C(n log(s+1)), and s log n=o(sn). For all s above a sufficiently large constant depending on C these losses are dominated by the orbit deficit, with arbitrarily large resulting rate per n. Thus it suffices to compare finitely many local carrier types and every strict gap is an exponential gap.

## Prove the two winners, rather than fitting a crossover

Use 0<z<1, where P_a decreases with a. Among odd parity carriers other than the transposition, a longer even cycle gives at most P_4. A transposition with at least one odd cycle gives at most P_2 P_3; at least three even cycles contribute at most P_2³<P_2 P_3. But P_4−P_2P_3=z²(1−z²)/4>0. Thus P_4 strictly dominates that entire competing bank in the lower-tail tilt at alpha<2. For alpha>1, the transposition has a strictly increasing upper-tail rate and the 4-cycle a strictly decreasing lower-tail rate until 2. Each is zero at its own mean and positive at the other's mean (understand the transposition endpoint by its limiting rate). This gives one crossover, the unique solution I_{2}=I_{4}.

For even parity, apart from a 3-cycle, a carrier with even cycles has at least two, and hence is bounded by P_2². If all its lengths are odd, it is bounded by P_5 or by P_3². Both are strictly below P_2² on 0<z<1: the first difference is (1−z²)(3+z²)/16, and for the second use P_3<P_2. Thus, between 3/2 and 2, only the growing upper-tail I_{3} and the falling lower-tail I_{2,2} compete. Their unique equality gives alpha_e. In this case I_{3}=D_B(alpha/2||3/4), and I_{2,2}=2D_B(alpha/4||1/2), with D_B the Bernoulli relative entropy. The minimum of the two stated rates in each parity is exactly −lim n^(−1) log P(silence).

## The two typical windows

At odd k=n+O(sqrt(n)), or even k=3n/2+O(sqrt(n)) with parity respected, silence occurs with probability tending to one. Take a linear number of disjoint fixed carrier supports. Each has chance comparable to n^−1/2 by the binomial law. For two disjoint supports the only shared random bits are the comparisons between the supports themselves. Condition on those O(1) bits: the local mass for each carrier changes by a factor 1+O(n^−1/2), uniformly, since its required binomial value moves by at most a constant and starts within O(sqrt(n)) of the mean. The remaining measurements are disjoint, so pair covariances are o(1) relative to the product of the probabilities. The number of hits has divergent expectation and vanishing relative variance.

This is a linear-sized random-tournament rewrite classification, not a general path-count closure theorem.

## Replay

The code checks the outside cycle law literally through length 12, and checks local conditional moments with an independent tilted pattern enumeration. The crossover numbers above use scalar bisection on the two rate equalities.

```js
function replay(){
 let cases=0,terms=0;
 function w(x,S){return S.reduce((z,v,i)=>z+((x>>v^x>>S[(i+1)%S.length])&1),0);}
 for(const a of [2,3])for(let same=0;same<a;same++)for(const z of [.07,.15,.3,.5,.8,1]){
  const U=Array.from({length:a},(_,i)=>i),V=Array.from({length:a},(_,i)=>i<same?i:i+a-same);
  let norm=0,p=0,q=0;
  for(let x=0;x<1<<(2*a-same);x++){
   const m=w(x,U),b=z**m;norm+=b;p+=b*m;q+=b*w(x,V);terms++;
  }
  const goal=a===2?1:same<2?1.5:1+p/(3*norm);
  if(Math.abs(q/norm-goal)>1e-12)throw Error([a,same,z,q/norm,goal]);cases++;
 }
 for(const x of [.06,.11,.32,.94])for(let a=2;a<=12;a++){
  const u=(1+x)/2,v=(1-x)/2;let m=0;
  for(let y=0;y<1<<a;y++)m+=x**w(y,Array.from({length:a},(_,i)=>i))/2**a;
  if(Math.abs(m-(u**a+v**a))>1e-12)throw Error("pgf");
 }
 return {cases,terms};}
console.log(replay());
```
