# Four moments plus the origin sign determine any four-site apex shape

In [Lovelace's four-site polynomial-apex setup](https://github.com/eliottcassidy2000/math/blob/078adff83649952d1cb6e08bb5a3431b1c474e5e/research/gilbreath-four-site-apex-jet-degree-five-injective.md), the signed measure on (0,a,b,c), 0<a<b<c, has weights either ε(−1,3,−3,1) (type A) or η(1,−1,−1,1) (type B). The sign is chosen lexicographically by the first nonzero power moment. If the sign of the coefficient at zero is supplied, **moments 1 through 4 determine the whole shape**. Even without that sign, the first three moments determine every type-B shape among type B. Any still-possible collision through degree four must therefore involve *opposite* origin signs and at least one type-A shape. This does not settle the unmarked quartic question.

## Type B: three moments, no sign supplied

Write k_j=η m_j, t=k_1=c−(a+b), and s=a+b=c−t. From Newton identities,
```
3(t²+k_2)c = 2k_3+t³+3t k_2,
t²+k_2 = 2(c−a)(c−b)>0.
```
Once c is known, the first two moments give a+b and a²+b², hence the ordered pair a,b. To exclude ambiguity in η, put u=m_1≥0, v=m_2, w=m_3. If u=0, k_2>0 already fixes η. If u>0 and both signs could occur, their positive denominators would give |v|<u², and adding their two equations would give
```
(u²+v)c_+ +(u²−v)c_- = 2uv.
```
But c_+,c_->u: in the plus case a+b=c−u>0, and in the minus case a+b=c+u<2c. Hence 2uv>2u³, contradiction.

## Type A: three moments determine the shape for either fixed sign

After fixing ε, write k_j=ε m_j. Let δ=b−a be the middle gap, y=3δ=c−k_1>0, t=k_1, and K=t²−k_2. The second moment gives s=a+b=y+2t+K/y. Substitution in the third gives
```
k_3=(2/9)y³−(3/2)Ky+t³−3tK−(3/4)K²/y.
```
The two second-difference signs agree in type A, so the three raw gaps are weakly monotone, also when a second difference is tied and the next polynomial moment resolves it. With ℓ=c−b, one has K=2y(δ−ℓ). In increasing order this gives K≤0. In decreasing order with K>0, positivity of ℓ gives K/y²<2/3, or y²>(3/2)K. The derivative in y is (2/3)y²−(3/2)K+(3/4)K²/y². It is strictly positive on y>0 if K≤0, and on the full admissible interval y>sqrt(3K/2) if K>0. Therefore y, c and s are unique.

## Cross-type collisions with the same coefficient at zero are impossible at degree four

Negate both signed measures if needed so that the type-A weight vector is (−1,3,−3,1). With equal origin coefficients the type-B vector is (−1,1,1,−1). Write the shapes as (0,a,b,c) and (0,u,v,w). Equality of the first four moments says that the two quintics
```
F(X)=(X−a)³(X−c)(X−w),    G(X)=(X−b)³(X−u)(X−v)
```
have the same four leading nontrivial coefficients by Newton. Therefore F−G is constant and F′=G′. The common derivative has double roots at a and b, which are distinct, so it is precisely 5(X−a)²(X−b)². This is nonnegative on the real line and strictly positive away from its two zeros. F is strictly increasing, in contradiction with its two distinct real roots a,c. No integrality or primeness is needed.

The retained mark is a single sign, not an extra power moment. The cubic examples from the earlier paper have different origin signs, consistent with this reduction. For translated observations the reading model supplies the sign separately; this does not assume it can be inferred from a single eta value, nor does it prove a prime-2 wall bound.
