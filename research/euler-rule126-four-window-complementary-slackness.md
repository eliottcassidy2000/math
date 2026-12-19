# Four-window certificate also localizes every optimal reserve at the first Rule 126 cap

The [four-window loss certificate](https://github.com/eliottcassidy2000/math/blob/c6466a19161bb8b9e945e7dbccace8f143181e54/research/rule126-first-cap-four-window-loss-certificate.md) implies more than a bound on the optimum. Work on either allowed side of the mandatory tight gap. Let ν be the available common measure there, σ a feasible retained stationary submeasure, and τ=ν−σ the lost reserve. For the specified true windows I_j, write U for their union, m for their multiplicity, and s_j for the transport slack B(min(1,x_j+b₀))−A(x_j). The exact certificate value is C=ν(U)−Σ_j s_j.

There is a three-term identity, valid for any feasible σ:

    τ(E) − C = τ(E ∖ U) + Σ_j (s_j − σ(I_j)) + ∫ (m−1)_+ dσ.

To prove it, expand the right side using Σ_j σ(I_j)=∫m dσ and 1_U=m−(m−1)_+. All three terms are nonnegative. Thus this reads off approximate complementary slackness even without knowing a maximizing measure or the exact b₀. The same identity applies over either integers or reals when the comparison windows have the stated reserve constraints.

The exact upper bounds on the loss and the four-window lower bounds give left residual <0.000216 and right residual <0.000056, fractions of total triples. Consequently every optimum loses less than 0.0216 percentage points of total mass outside the named left window and less than 0.0056 percentage points outside the three named right windows. The right bound also applies to the entire stationary mass on the overlaps, counted with multiplicity, and to the *sum* of unused slack in all three windows. These uses draw on the same budget, not independent allowances. The same conclusions hold for an ε-near optimum after adding ε to the budget.

Exact replay: use the four-window certificate's Q(√17) setup and its arrays options, cap, mass and function rat. Append:
~~~js
for(let i=0;i<2;i++){
 const upper=minus(div(rat(cap[2*i+1]),rat(cap[4])), div(rat(mass[2*i]),rat(mass[4])));
 const lower=div(rat(options[i][0]),rat(options[i][1]));
 if(sign(minus(minus(upper,lower),q(i===0?216n:56n,0n,1000000n)))>=0)
  throw Error("residual");
}
~~~

This is a statement about the fixed public Rule 126 transport problem, not a Rule 30 prize or a prime-gap estimate.