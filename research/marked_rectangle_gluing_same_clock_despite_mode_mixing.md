# Marked rectangle gluing can mix modes without changing its retained clock

[Euler's branch-marked product](https://github.com/eliottcassidy2000/abstract-structures/commit/26ee8fc3c4a18be135b0be0c34af0a55e236e17b) shows that a seam-position-dependent pairing need not be diagonal in cosines. For two equal input tilts there is nevertheless an exact invariant-subspace test. Full mixing of modes under one step does not entail loss of the underlying rational clock.

Fix t and y uniform on [0,1], and put x_±=F(y±t), where F folds the circle of length two. With probability a(y), use the same branch on both sides; otherwise use opposite branches, each sign fair. Let P_a be the resulting self-adjoint Markov operator for the two equal tilts. Its joint marginals are uniform. For all real f,
```
<f,(I−P_a)f> = (1/2) ∫ (1−a(y)) [f(x_+)−f(x_−)]² dy.
```
This follows by writing the left side as half the mean squared difference of f at the two endpoints. The two matched branches coincide and contribute zero.

If a<1 almost everywhere, the fixed subspace is **exactly** that of pure opposite pairing K_F(2t). Indeed equality in the quadratic form is equivalent to f(x_+)=f(x_−) almost everywhere, the same condition as for a=0. Its cosine description is constants when t is irrational, or exactly the frequencies divisible by b when t=a₀/b is reduced. Thus position-dependent coupling may create off-diagonal transitions among disappearing modes while retaining exactly the same rational clock.

If also a>0 almost everywhere, there is no −1 eigenspace. Use <f,(I+P_a)f>=(1/2)E[(f(X)+f(Z))²]. Its same-branch part is ∫ a(y)[f(x_+)²+f(x_−)²]dy, so it can vanish only if f vanishes on both branch images almost everywhere. The fair branch marginal is uniform, hence f=0. The spectral theorem now gives strong L² convergence of P_a^N to the orthogonal projection onto the fixed subspace. These strict inequalities are pointwise almost-everywhere assumptions, not uniform lower bounds.

For irrational t there is still **no uniform spectral gap**, regardless of the bounded position-dependent rule with a<1 a.e. By the Dirichlet-form comparison with a=0, the unit cosine tests satisfy
```
<e_j,(I−P_a)e_j> ≤ 1−cos(2πjt).
```
Right-hand values become arbitrarily small. Thus off-diagonal mixing does not create uniform mixing. If 0<β≤a≤1−α<1, the forms moreover obey α(I−K_F(2t))≤I−P_a≤(1−β)(I−K_F(2t)). The diagonal holding kernel dominates βI, so the lower end of the spectrum of P_a lies above −1 by at least 2β. These are form comparisons, not a claim that the variable operator is cosine-diagonal or that raw finite registrations inherit a uniform rate.
