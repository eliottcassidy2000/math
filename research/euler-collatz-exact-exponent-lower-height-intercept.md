# The exact Collatz envelope exponent also holds at intercept b=3

For the [shifted-moment argument](./collatz-joint-envelope-shifted-potential-exact-decay-exponent.md), the optimum coefficient exponent was proved with height condition n>λK+5. The same exact exponent holds with the weaker condition **n>λK+3**. Keep the same envelope W=max((1+1/λ)A,A+B/b), but use V(W)=W^q−a with **a=11/16**. Here q=log(log2/log(3/2))/log 3 and ρ=((1/2)^q+(3/2)^q)/2.

For W>2, concavity shows the added half-odd-step charge is largest at W=2, namely ((3+1/(2b))^q−3^q)/2. Paying this from the constant subtraction requires
```
a≥ L_b= ((3+1/(2b))^q−3^q)/(2(1−ρ)).
```
For 1<W≤2 the even child is killed, and the odd update is at most (1.5+1/(2b))W. The required inequality follows from W^q≥1 if
```
a≤ U_b=(ρ−(1.5+1/(2b))^q/2)/(ρ−1/2).
```
At b=3 these endpoints are approximately 0.670404 and 0.696124. For strict numerical certification one may use the elementary interval estimates 0.48807<q<0.48809, 0.96590<ρ<0.96592; substituting endpoints in the two expressions gives L_3<0.672 and U_3>0.695 (the two powers in L use respectively the upper and lower q bound). Hence a=0.6875 works. Larger b only relaxes both inequalities.

Iterating gives
```
Pr(uncertified by t) ≤ (((1+1/λ)^q−a)/(1−a)) * ρ^t.
```
The existing cyclic-rotation lower bound applies verbatim because every noncontracting multiplier word avoids the envelope independently of b. Thus the exact exponential rate remains ρ. The feasibility inequality L_b≤U_b has numerical equality at b≈2.8976384; this only locates the limit of this particular sufficient shifted-potential test, not the true threshold for the exponent.

This strengthens the coefficient-independent height intercept without making a claim about any individual surviving positive integer.
