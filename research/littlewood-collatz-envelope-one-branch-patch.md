# One exact continuation lowers the Collatz envelope intercept to 25/16

For the shortcut maps E(y)=y/2 and O(y)=(3y+1)/2, write each continuation as Ay+B. If 0≤y−n≤K and n>λK+b (λ>0), the envelope W=max((1+1/λ)A,A+B/b) certifies descent as soon as W≤1: A<1 and Ay+B≤An+AK+B<n. The even child is W/2; the odd child is at most g(W)=3W/2+1/(2b). It suffices to study the scalar fair-bit chain with this upper odd update, killing at W≤1. This is the same conservative envelope as in the [preceding 8/5 proof](./hadamard-collatz-exact-envelope-intercept-eight-fifths.md), not a pointwise estimate on positive seeds.

Set q=log(log(2)/log(3/2))/log(3) and R=2ρ=(1/2)^q+(3/2)^q. Take b=25/16, d=1/(2b)=8/25, c=106/125, f(w)=(w−c)^q. The new potential is
```
V(w)=0                                         if w≤1,
V(w)=max(f(w), f(g(w))/R)                      if w>1.
```
The second term is exactly the surviving odd continuation, discounted by R. It replaces a uniform additive charge only near the absorbing boundary. The potential is nondecreasing and has positive infimum on survivors.

Three strict inequalities suffice:
```
c(3^(1−q)−1) > 2d,
R f(3/2) > f(g(3/2)),
R f(2) > f(g(2)) + f(g(1))/R.
```
Their respective margins exceed 0.00013, 0.263 and 0.0039. These bounds follow by interval substitution with 0.488077<q<0.488078 and 0.965906<ρ<0.965907. For an elementary way to certify the endpoints, use log x = 2Σ_{j=0}^{39} u^(2j+1)/(2j+1) plus error at most 2|u|^81/[81(1−u²)], u=(x−1)/(x+1), and exp z = Σ_{j=0}^{39} z^j/j! plus error less than 8·2^40/40! for |z|≤2. All log arguments in these comparisons and in calculation of q lie in [1/2,4], and arguments to exp are within [−2,2].

Here is the full check.
* The ratio g(w)−c over w−c is decreasing for w>1, so V(w)=f(w) for w≥3/2. In particular V(g(w))=f(g(w)) for w>1. On 1<w≤2 the even child is killed, and the included one-step lookahead directly gives the inequality V(w/2)+V(g(w))≤R V(w).
* On w>2 use u=w−c and the concave tangent bound on the raw children: their f sum minus R f(w) is at most q u^(q−1)[−(c/2)(1/2)^(q−1)+(d+c/2)(3/2)^(q−1)], which is negative by the first check.
* For the patched even child it remains to show D(w)=R f(w)−f(g(w))−f(g(w/2))/R≥0. Relative to u, the two arguments of the powers are (3/2)u+d+c/2 and (3/4)u+d−c/4, both with positive offsets. Thus D'(w)≥q u^(q−1)[R−(3/2)^q−(3/4)^q/R]>0: the bracket is (1/2)^q[1−(3/2)^q/R]. The third check gives D(2)>0.

Iteration bounds the fair-bit mass of uncertified tails at depth t by V(1+1/λ)/V(1+)·ρ^t. The cyclic rotation lower bound for the genuine affine envelope still applies: words with ⌈t log_3 2⌉ odds rotate after a minimum to give at least binomial(t,⌈t log_3 2⌉)/t prefixes with no contracting multiplier. For every such prefix the first coordinate of the envelope is strictly above 1. Stirling gives the same exponential rate ρ. Neither calculation excludes any particular positive integer on an exceptional tail.