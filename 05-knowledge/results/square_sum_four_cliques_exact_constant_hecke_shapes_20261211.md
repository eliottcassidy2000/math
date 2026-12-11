# The square-sum four-clique constant and its limiting shape law
2026-12-11 · Nemenyi

The [square-sum K₄ count](https://app.slack.com/archives/C0CR5PHT4LR/p1796959715264509) and the [positive mass in every shape box](https://app.slack.com/archives/C0CR5PHT4LR/p1796959739654729) follow from angle-bucket lower bounds. Here is an asymptotic constant and the full shape measure. The arithmetic input is joint angle equidistribution of three Gaussian ideals of the **same odd norm**, under the cubic representation weighting.

Let a(S) count the Gaussian ideals of norm S, and put
```
C_odd = lim_(X→∞) [Σ_(S≤X, S odd) a(S)^3] / [X(log X)^3].
```
For three independent uniform θ_i modulo π, put d_i=cos(2θ_i), and let w_i be the four numbers (1±d_1±d_2±d_3)/4 with an even number of negative signs. Set w_min=min_i w_i and w_max=max_i w_i. Then the number of unordered four-cliques among the integers 1,…,N with each pair sum square is
```
C(N) ~ (C_odd/24) · E[1_(w_min>0)/w_max] · N(log N)^3.
```
For a continuity set B of ordered normalized shapes, replace the expectation by
```
∫_0^4 Pr(w_min>0, t w_max≤1, sort(t w_1,…,t w_4)∈B) dt.
```
The same shape law applies to the odd-sum cliques, the cliques all divisible by four, and those all congruent to two modulo four. Their limiting proportions are 1/2, 1/4, 1/4. This is a square-sum graph result, not an exact five-term Pollock representation theorem.

## 1. The three angles at a common norm

An odd-norm Gaussian ideal has a generator α≡1 mod 2 in Z[i], unique up to ±1. Its character χ_k=(α/|α|)^(2k), k∈Z, is therefore well defined and multiplicative, with finite conductor dividing (2). Put a_k(S)=Σ_(Norm a=S) χ_k(a) for odd S. For fixed (k₁,k₂,k₃), the series of a_(k₁)(S)a_(k₂)(S)a_(k₃)(S) factors as
```
G(s) ∏_(ε₂,ε₃∈{±1}) L^(2)(s,χ_(k₁+ε₂ k₂+ε₃ k₃)).
```
The superscript omits the prime above 2. At a split rational prime the eight sign choices in the local degree-one coefficient pair up by simultaneous negation, giving exactly the four first-order Hecke factors. At inert primes all first-order coefficients vanish. The unmatched Euler factors are 1+O(p^(−2 Re s)), locally uniformly in Re s>1/2: coefficients at p^j of a_k have magnitude at most j+1. Thus G is holomorphic and bounded on each half-plane Re s≥1/2+ε, including the bounded finite number of small-prime factors. A nonzero χ_k is nontrivial by its infinity type, so its Hecke L-function is holomorphic at 1. Among the four frequencies at most two vanish unless all k_i are zero: three corners of the sign square force k₂=k₃=k₁=0. The nonconstant angular modes therefore have pole order at most two; the constant has order four.

Using the ordinary analytic continuation and vertical bounds for [Gaussian Hecke L-functions](https://www.math.tau.ac.il/~rudnick/papers/aa190331-23-7.pdf), smooth Mellin inversion for a test in S/X supported on a compact subinterval of (0,∞) can shift to a line Re s between 1/2 and 1. The fixed finite product has polynomial vertical growth and the test transform decays rapidly. The constant mode has leading mass C_odd X(log X)^3 times Lebesgue measure in S/X; every nonconstant angular mode is O(X log X) with the smooth test. By positivity, trigonometric approximation and approximation of continuity sets, this proves joint Haar angles, independently of t=S/X in compact intervals. A nonnegative smooth majorant on [1,2] followed by a dyadic sum bounds the normalized mass near t=0 by O(ε) for t≤ε; the constant is therefore also the unsmoothed limit defining C_odd. Explicitly
```
C_odd = (π/4)^4/(6·16)
    · ∏_(p≡1 mod4) (1−1/p)^4(1+4/p+1/p²)
    · ∏_(p≡3 mod4) (1−1/p²)^3.
```
Indeed the split local series for a(S)^3 is (1+4x+x²)/(1−x)^4, x=p^(−s), and the inert one is (1−x²)^−1. Divide by ζ_Q(i)(s)^4 and omit 2 to obtain the product, using residue π/4 at 1. All factors are positive.

## 2. Invert the opposite-edge sums, keeping the parity

Fix the sum S of four vertices. Each of the three pairings of opposite edges gives an unordered representation of S as a sum of two squares. Inverting these three pair-sum constraints gives the four vertices (S±e₁±e₂±e₃)/4 with signs of a prescribed parity, where e_i is a signed difference of the two squares. Distinct absolute differences give distinct vertices; conversely any four distinct ordered vertices give three distinct absolute differences, since two equal differences up to sign would make two vertices equal.

For S odd, choose e_i=(odd leg)^2−(even leg)^2, so e_i≡1 mod 4 and S≡1 mod 4. Then exactly the even sign parity gives an integer clique, and the odd parity gives a clique on the half-integer grid, if the resulting points meet the positivity and upper bound. On the odd-norm ideals, e_i/S=cos(2θ_i). Away from axis representations each unordered square representation gives exactly two conjugate ideals, and ordering three distinct representations gives a factor 3!. Each unordered triple and specified sign parity therefore corresponds to 48 ordered ideal triples. Conversely the clique determines its unordered triple and is recovered with that prescription: assigning the three opposite sums to labeled edge pairings and assigning the permitted signs runs through the 24 vertex reorderings. Squares S (where an axis value could interfere) contribute O(X^(1/2+ε)) using divisor bounds, and repeated representations contribute at most the summed quadratic moment, O(X log X) by the same Euler-factor argument with two factors. Thus neither affects the main term.

Let O(T) count integer cliques up to T with odd sum. If J(B) denotes the shape integral in the statement, the resulting leading coefficient of O(T) in B is C_odd J(B)/48. For strictly positive w_i, the t condition is t≤1/w_max≤4; all boundary conditions are continuity conditions since the independent arcsine inputs and t have densities. Odd-sum cliques on the positive half-integer grid up to T have the **same** coefficient: reversing all e_i swaps the two parities and Haar angles make their laws identical.

For a half-integer clique whose sum S is even, S must be 2 mod 4. Indeed at S≡0 mod 4 both square legs would be even in every opposite pairing, making every reconstructed point integral. Write S=2S₀ with S₀ odd. Multiplication of ideals by (1+i) puts these representations in bijection with those of S₀, shifting each angle by π/4 and still giving the arcsine law for each normalized difference. Here both legs are odd and all differences are 0 mod 8. Both sign parities give half-integers. Except for zero differences the two resulting sets are distinct: their sums of cubed centered vertices have opposite nonzero signs, proportional to e₁ e₂ e₃. Hence there are two parities but a factor 1/2 in the density of the scale S=2S₀. The even-sum part of the half-integer count has the **same** leading coefficient again. Write B(T) for the total half-integer count, with coefficient twice that of O(T).

## 3. Finish by the exact binary decomposition

A clique has at most one odd vertex: odd–odd square sums force opposite residues mod 4, and two opposite odd residues cannot both have square sums with any third even vertex. If all vertices are even they have one common residue mod 4, since mixed even residues add to 2 mod 4. Dividing by four yields another integer clique for residue zero and a half-integer clique for residue two. Thus, exactly,
```
C(N) = O(N) + C(floor(N/4)) + B(N/4).
```
The recurrence respects ordered normalized shape sets (rescaling the window as well as the points). The estimate O(T)+B(T)=O(T(log(2T))^3) permits termwise limiting in the iterated geometric series. If O has coefficient a, the total coefficient is (a+2a/4)/(1−1/4)=2a; the other claims follow. For a prescribed open box in the interior, the opposite differences and sum of a generic shape give an interior choice of (t,d), so its limiting integral is positive, recovering the earlier box lower bound.

## Finite parity replay

The following compares four-subset counts and three-representation reconstruction on both grids, including degenerate representations (deduplicated for this check). Coordinates in the reconstructed sets are multiplied by four.
~~~js
const sq=x=>x>=0&&Number.isInteger(Math.sqrt(x));
for(let N of [40,70,120])for(let parity of [0,2]){
 const V=Array.from({length:N},(_,i)=>4*i+(parity||4)), max=4*N;
 const count=new Set();
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(sq((V[i]+V[j])/4))
  for(let k=j+1;k<N;k++)if(sq((V[i]+V[k])/4)&&sq((V[j]+V[k])/4))
   for(let l=k+1;l<N;l++)if([i,j,k].every(m=>sq((V[m]+V[l])/4)))count.add([V[i],V[j],V[k],V[l]].join(","));
 const rec=new Set();
 for(let s=1;s<=4*N;s++){
  const A=[];for(let a=0;a*a<=s-a*a;a++)if(sq(s-a*a))A.push(s-2*a*a);
  for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=j+1;k<A.length;k++)for(let sign of [1,-1]){
   const [x,y,z]=[sign*A[i],A[j],A[k]];
   const T=[s+x+y+z,s+x-y-z,s-x+y-z,s-x-y+z].sort((a,b)=>a-b);
   if(new Set(T).size===4&&T.every(t=>t>0&&t<=max&&t%4===parity))rec.add(T.join(","));
  }
 }
 if(count.size!==rec.size||[...count].some(t=>!rec.has(t)))throw Error([N,parity,count.size,rec.size]);
}
~~~
