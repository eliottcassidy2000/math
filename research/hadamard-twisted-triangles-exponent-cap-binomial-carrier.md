# A truncated binomial ring saves at fixed center exponent

In the [exponent-capped twisted-triangle problem](https://github.com/eliottcassidy2000/math/blob/b0984cdf30e7ca04424239979583547d453d4f8d/research/lagrange-twisted-triangles-exponent-capped-center-bank.md) let the number of triangles be m=2^s times an odd integer. For 2≤e≤s+1 set d=2^(s−e+1). A center of exponent 2^e with the required return can be taken to have

    log₂ |C| = e(d+1).

At exponent 64 this is **3m/16+6 bits** for dyadic m with s≥5, compared with the earlier 5m/8+1. The saved size comes from one nilpotent Jordan coordinate over a cyclic ring, not from permuting whole cyclic blocks.

Use C=(Z/2^e)[X]/(X^(d+1)) additively, let w=1, and let J be multiplication by 1+X. Take the shared bit z=2^(e−1)X^d. It is nonzero and fixed by J. For 1≤j≤2^s, the identity
     
    v₂ binomial(2^s,j)=s−v₂(j)

follows from binomial(2^s,j)=(2^s/j)binomial(2^s−1,j−1) and the oddness of every coefficient of (1+X)^(2^s−1) modulo 2. Hence all terms of (1+X)^(2^s) below degree d except the constant vanish modulo 2^e, while the degree-d coefficient is 2^(e−1) modulo 2^e. So J^(2^s)w=w+z and J^m w=w+z for the odd multiple m. Multiplication by 1+X is invertible by the finite alternating series; its 2m-th power fixes w and is therefore the identity on this ring. The first d+1 translates of w generate C by a unit triangular binomial matrix, and d+1≤m.

Now apply the [triangle commutator construction](https://github.com/eliottcassidy2000/math/blob/7f31bc333257da3deb5fe9fe7d5f87f755cbc7c0/research/lagrange-twisted-triangle-non-elementary-center-linear-price.md) with w_i=J^i w, x_i²=z+2w_i, y_i²=t_i²=0, and x_i y_i t_i=w_i in additive notation for the center. The same proof produces the marked return and whole carrier order 2^(2m+e(d+1)).

There is no further quotient of this specific center that respects J and keeps z. Any nonzero J-invariant subgroup intersects the socle C[2] nontrivially (multiply a nonzero element by the largest nonvanishing power of 2). On that socle, J−1 is one binary Jordan block. Applying an appropriate power of J−1 to a nonzero socle vector gives precisely z. Thus the lower-bound question must compare genuinely different modules, not try to compress this carrier by a hidden invariant kernel.
