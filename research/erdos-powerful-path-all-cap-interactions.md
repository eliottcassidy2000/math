# All mixed cutoff interactions on the ordered path simplex

Let x_1<=...<=x_d be the ordered uniform points on [0,1], i.e. uniform volume on the optimal cover simplex of the alternating 2d-path. For each named left site j impose the same prime cap T^((1-delta)/2), with 0<=delta<1/2. Its Dickman loss is
```
L_j = 1-rho(x_j/(1-delta)) = [log(x_j/(1-delta))]_+ .
```
Here only the Dickman branch with argument in [0,2] occurs. Extend [Shannon's one-cap formula](https://github.com/eliottcassidy2000/math/blob/9ca5983205e0f4211f4ea3fbba7c34a393136e7b/research/erdos-powerful-dickman-first-loss-exposed-face.md) and [Euler's two-cap correction](https://github.com/eliottcassidy2000/math/blob/4c74f11679a56f9d181f443485555121700dc80f/research/erdos-powerful-path-two-cap-interaction.md) to any nonempty set J of named sites. Write s=|J|, j0=min J, c=d-j0+1 and A_l=#{j in J : j-j0+1 <= l}. Then the isolated J-way interaction is
```
E[prod_(j in J) L_j]
 = binom(d,c) * prod_(l=1)^c l/(l+A_l) * delta^(c+s)
   + O_d(delta^(c+s+1)).
```
In the lost fraction for a whole bank of caps, this term enters inclusion–exclusion with sign (-1)^(s+1). It is not the product of marginal losses. For example the top three sites give binom(d,3) delta^6/8 at first triple order. More generally the top s sites give binom(d,s) delta^(2s)/2^s, despite their marginal loss orders differing from one another.

## Exact analytic formula and all Taylor coefficients

Condition on the number h of uniform points in (1-delta,1]. It is binomial(d,delta); the term is zero for h<c. Conditionally the rescaled cap points have the order-statistic law 0<V_1<...<V_h<1 of h independent uniforms. The named cap picks V_(q_j) with q_j=j-d+h. Thus the exact answer is
```
sum_(h=c)^d binom(d,h) delta^h(1-delta)^(d-h)
  E prod_(j in J) log(1 + [delta/(1-delta)] V_(q_j)).
```
This is an absolutely convergent coefficient algorithm on |delta/(1-delta)|<1 for real delta in the stated range. Expand each log into its power series, indexed by exponents a_j>=1 with coefficient (-1)^(a_j+1)/a_j. Every required moment is the explicit product
```
E prod_(j in J) V_(q_j)^a_j
  = prod_(l=1)^h l/(l+sum_(j:q_j<=l) a_j).
```
Indeed the ratios R_l=V_l/V_(l+1), with V_(h+1)=1, are independent with density l x^(l-1): the ordered uniform density is h!, and the triangular Jacobian in ratio variables is prod_l R_l^(l-1). Since V_q=prod_(l=q)^h R_l, each moment factors. The leading term comes exactly from h=c and all a_j=1. At s=2 and J={j<k}, putting r=d-k+1 recovers (c+2-r)/[(c+1)(c+2)] for the order-statistic product. This calculation concerns the limiting cover-face density, not the existence of large windows or an upper bound on individual starts.
