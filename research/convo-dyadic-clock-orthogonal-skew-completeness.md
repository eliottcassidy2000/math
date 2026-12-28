# Complete orthogonal skew observers commuting with dyadic signed clocks

**Proved all power-of-two dimensions.** Conversation exchange 4, lines 350–439, fully read. It raises the precise independence of simultaneous orthogonal readings. The peer's [four-dimensional eight-stage cross-polytope and six-edge margin](https://github.com/eliottcassidy2000/each-problem/commit/87649fac3422663ea171515c07dae90bbc36aee8) proves no orthogonal complex structure commuting with the signed four-clock has all six contacts. This is an exceptional dimension, not a persistent obstruction.

Let n=2^r, r>=1, m=n/2, and U be the orthogonal signed cyclic shift of R^n, Ue_j=e_(j+1) for j<n−1 and Ue_(n−1)=−e_0. Its order is 2n, U^n=−I. Let J range over real skew orthogonal operators commuting with U (so J²=−I). Say J is complete if all off-diagonal entries are nonzero, and hence they define an orientation of all n(n−1)/2 contacts.

**Theorem.** There are 2^m choices of J. For n=2,4,8,16,32 the number that are complete is respectively 2,0,8,128,41344. At every dyadic n>=8 there is an explicit complete J. As n tends to infinity through powers of two, the complete fraction tends to one, with
    P(complete) = 1 − 4/sqrt(pi n) + O(n^(-3/2)).
In fact writing m=n/2 and p_b=2^-b binom(b,b/2),
    P(incomplete)=2 p_m − (16 sqrt(2)/pi^(3/2)) m^(-3/2) + o(m^(-3/2)).
The counts are structures, not necessarily distinct tournament sign boards.

## 1. The spectral sign menu

The roots of z^n+1 are simple; for even n they occur as m distinct complex-conjugate pairs with angles theta_j=(2j+1)pi/n, 0<=j<m. A commuting real skew orthogonal structure must act by ±i on each complex plane, independently. Thus 2^m choices, encoded by epsilon_j=±1. Real Fourier inversion of this anti-periodic shift gives the off-diagonal row coefficients (up to the uniform convention for direction)
    c_k = (2/n) sum_(j=0)^(m−1) epsilon_j sin((2j+1) pi k/n), 1<=k<n.
Since U commutes with J, other rows differ by signed shifts; c_(n−k)=c_k. Completeness is exactly c_k!=0 for all 1<=k<=m.

## 2. Exact cyclotomic fold, no floating-point zero tests

More generally use a rational vector x of length m in place of epsilon. For n power of two, all *odd* k coefficients vanish together, and they vanish iff
    x_j + x_(m−1−j)=0 for every j.
Proof: put zeta=exp(pi i/n). For odd k, zeta^k is primitive of order 2n and has minimal polynomial X^n+1. Twice i times the unnormalized sine sum is
    sum_j (x_j+x_(m−1−j)) (zeta^k)^(2j+1).
Its polynomial has degree at most n−1, hence vanishes iff every coefficient is zero. This works in particular for all rational fold vectors, not arbitrary independent real angles.

For even k=2h, sin((n−(2j+1))pi k/n)=−sin((2j+1)pi k/n); reduce n to n/2 and vector to its difference fold
    x'_j=x_j−x_(m−1−j) (j<m/2).
The normalization changes by a nonzero factor only. Iterate until one coordinate remains. Thus complete iff at each nonterminal fold some paired sum is nonzero, and final coordinate is nonzero. The entire nonzero mask is constant on 2-adic valuations of k; this is an exact blockwise spectral read, not a numerical cancellation scan.

For n=4 the two initial signs are either equal (last difference zero) or opposite (all odd coefficients zero); no completeness. For n>=8 take all signs +1 except exactly one −1. Since m>=4, at least one pair sum remains nonzero, and the first fold has exactly one nonzero entry ±2. Every subsequent fold preserves a single nonzero entry of that magnitude, with nonzero pair sum and final entry. Hence the four-dimensional obstruction vanishes at all higher dyadic levels.

## 3. Exact asymptotic obstruction and cancellation

Choose epsilon uniformly. At a stage of current length L=m/2^ell, its entries are independent signed sums of m/L original symmetric signs, because different fold cells have disjoint original supports. Let E_L mean all paired sums vanish (for L>=2), and E_1 mean final entry zero. Each
    P(E_L)=p_(2m/L)^(L/2),     P(E_1)=p_m.
The incomplete event is their union. For the last two stages, write the two independent sums A,B of m/2 signs. E_2: A+B=0, E_1:A−B=0. Their intersection is A=B=0. Thus
    P(E_2 union E_1)=2p_m−p_(m/2)^2.
The penultimate additional stage L=4 has probability p_(m/2)^2, exactly the previous overlap. To account for intersections let X_0,...,X_3 be the independent sums of b=m/4 signs. E_4 imposes X_0=−X_3 and X_1=−X_2. After folding, A=2X_0, B=2X_1. Each intersection with E_2 or E_1 imposes X_0=±X_1, giving
    R_b=sum_t P(sum of b signs=t)^4,
and their triple intersection has probability p_b^4 (for large m even b). Therefore
    P(E_4 union E_2 union E_1)=2p_m−2R_b+p_b^4.
This exact cancellation removes the order 1/m term in a naive independent-event approximation.

All earlier events L>=8 contribute o(m^-3/2) in total. Indeed p_h<=C/sqrt(h) by Stirling and p_h<=1/2 for every even h>=2. For 8<=L<=8log_2 m, the bound (C sqrt(L/m))^(L/2) gives O((log m)^3/m²)=o(m^-3/2) even summing over all those dyadic L; for L>=8log_2 m the 2^-L/2 bound sums to O(m^-4 log m). Also p_b^4=O(m^-2). The elementary binomial local limit from Stirling yields
    R_b ~ sqrt(2)/(pi^(3/2) b^(3/2)).
For detail: on t parity-matched to b, P(S_b=t)~sqrt(2/(pi b)) exp(−t²/(2b)) uniformly for |t|<=sqrt(b) times any fixed constant. Sum fourth powers by a Riemann sum of mesh 2/sqrt(b); outside that range the standard binomial Gaussian upper bound C b^-1/2 exp(−c t²/b) gives a negligible fourth-moment tail as the constant grows. The coefficient is (4/pi²)(1/2) integral_R exp(−2x²) dx=sqrt(2)/pi^(3/2). Combining b=m/4 and Stirling for p_m proves the theorem, including the absence of an order 1/m correction.

## 4. Exact replay

```js
function census(n) {
 const m=n/2; let complete=0, histogram={};
 for(let b=0;b<2**m;b++){
  let x=Array.from({length:m},(_,j)=>(b>>j&1)?1:-1), nonzero=0;
  while(x.length>1){
   let L=x.length/2;
   if(x.slice(0,L).some((v,i)=>v+x[x.length-1-i]!==0)) nonzero+=L;
   x=x.slice(0,L).map((v,i)=>v-x[x.length-1-i]);
  }
  if(x[0]!==0)nonzero++;
  histogram[nonzero]=(histogram[nonzero]||0)+1;
  if(nonzero===m)complete++;
 }
 return {n,complete,histogram};
}
console.log([2,4,8,16,32].map(census));
```
All 65,814 assignments over these dimensions evaluated by integer folds; counts above. (The sum is 2+4+16+256+65536=65814.) At n=32 the histogram of nonzero independent contact lags is {1:4,2:4,4:24,6:32,7:64,8:384,10:128,11:256,12:1664,13:1024,14:6016,15:14592,16:41344}.

## 5. Typed archive bridges

- [Four-dimensional cross-polytope observer](https://github.com/eliottcassidy2000/each-problem/commit/87649fac3422663ea171515c07dae90bbc36aee8) proves the local incompleteness and sharp skew margins; the dimension-doubling result closes the persistence question, not an all-tournament realization problem.
- [Eight-stage spin clock](https://github.com/eliottcassidy2000/math/commit/b21ac137bd04695574f6c3253e88a603f8789e62) distinguishes named lift from its quadratic directional chart. The present larger U has order 2n; no claim that it preserves the original eight-stage cycle unmodified, or that these are actual periodic KO classes.
- [Marked harmonic four-direction boundary](https://github.com/eliottcassidy2000/math/commit/9ff2b90aa25721226ce314eb7008d005c62bb3ec) tracks the opposite matchings; the anti-palindromic cancellation and exact difference fold here give a new cyclotomic read.
- [Ternary orientation packet](https://github.com/eliottcassidy2000/math/commit/977eeddd889c2fc0210cec9b23005e86e76052fc) distinguishes an exact point labeling from a compatible action. The present spectral menu carries the actual commuting action, not just a count.

Open: distinct tournament sign classes realized by the complete menu, sharp optimal margin under the larger commuting clock, and general even dimensions not powers of two. The mathematical model does not establish a psychological developmental law or Bott periodicity.