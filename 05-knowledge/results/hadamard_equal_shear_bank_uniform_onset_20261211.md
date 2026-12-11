# A uniform all-distinct pencil onset for growing equally spaced banks

The [fixed-bank cubic law](hadamard_equal_shear_bank_simultaneous_pencil_split_20261211.md) admits a joint limit. For fixed integer \(D\ge2\), put \(t_0=D^{-1/2}\) and \(h=t-t_0\). There is \(h_D>0\) such that for Haar unimodular lattices and the \(K+1\) marks \(0,D,\ldots,KD\), uniformly for \(0<h<h_D\) as \(K\to\infty\),
\[
 \Pr(\text{all }K+1\text{ marks successful with distinct pencils})
 = \frac{136}{9D^{3/2}\zeta(2)}
      \frac{h^3}{K^3}\left(1+O_D(K^{-1})\right).
\]
In particular \(h\) may shrink arbitrarily fast as the bank grows. This is a Haar statement; a finite arithmetic slope sample needs its own error bound to resolve a neighborhood this small.

## Why the exact recurrence has no accumulating error

The earlier block argument rules out mixed partitions near the cutoff uniformly in \(K\). For any three consecutive distinct marks, shear the first mark back to offset zero. The same compact three-mark geometry applies at every position. Below a fixed \(h_D>0\), the first pair is a negative determinant-one basis oriented with positive horizontal coordinates, and the third vector's coordinates in that basis are exactly \((-1,2)\). This follows from convergence to the unique pair corners and discreteness of integral coordinates, for this single three-mark chart; \(h_D\) is independent of position and bank length. Undoing the shear preserves the coordinate identity. Thus \(v_{i+2}=2v_{i+1}-v_i\) holds on the entire distinct branch, and implies \(v_i=(1-i)v_0+i v_1\) with no accumulated approximation. Conversely if a basis gives this sequence and each mark is short, the vectors are primitive and distinct and each is the only line for its mark.

Use \(v_0=(t-a,b)\), \(v_1=(t-c,d-D(t-c))\). Exact conditions are
\[
 a_i=a+i(c-a),\quad b_i=b+i(d-b)-Di(i-1)(c-a),\quad a_i\ge |b_i|.
\]
The endpoint determinant condition is
\[
 D(t-a)(t-c)-(t-a)d+(t-c)b=1 .
\]
In the relevant corner \(a,c,|b|,|d|=O_D(h)\), because the two-diamond determinant maximum has a strictly positive linear deficit in each corner parameter.

## Uniform scaling of the three reads

Set \(a=h A,\ b=h B,\ c=h(A+Y/(DK^2)),\ d=h(B+X/K)\). The exact constraint at \(u=i/K\) becomes
\[
 |B+Xu-Yu^2+Yu/K|\le A+Yu/(DK).
\]
The scaled \((B,X,Y)\) stay in one bounded set when \(K\) is large, uniformly in \(h\). Interpolate the left-side quadratic at \(0,\lfloor K/2\rfloor/K,1\). Its values there are \(O_D(1+|Y|/K)\) because \(A\) is bounded, and the inverse interpolation matrix is uniformly bounded. Absorb the resulting multiple of \(|Y|/K\) for large \(K\).

On this compact set the determinant equation is
\[
 D(t-h A)^2+O_D(h/K)=1 .
\]
Its unique relevant root is \(A=1+O_D(K^{-1})\), since \(t-h=t_0\); the derivative in \(A\) has absolute value \(2h\sqrt D\,(1+O_D(K^{-1}))\). The substitution Jacobian is \(h^4/(D K^3)\). Thus the determinant coarea measure, including the Haar normalization, is
\[
 \frac{h^3}{2D^{3/2}\zeta(2)K^3}(1+O_D(K^{-1}))\,dB\,dX\,dY
\]
on the permitted domain. The determinant root exists uniformly for every point in a fixed compact neighborhood of the limiting domain, by the same derivative estimate.

The permitted domain is squeezed between the continuous polynomial balls
\[
 \|B+Xu-Yu^2\|_{\infty,[0,1]}\le 1-O_D(K^{-1}),
 \qquad
 \|B+Xu-Yu^2\|_{\infty,[0,1]}\le 1+O_D(K^{-1}),
\]
respectively inside and outside. The mesh changes the supremum by \(O_D(K^{-1})\) on the bounded coefficient set. These balls have volume equal to the cube of the radius times the unit polynomial volume \(272/9\) computed in the fixed-bank paper. This proves the uniform formula. Substituting \(h\sim(Dt^2-1)/(2\sqrt D)\) recovers the serial constant \(17/(9D^3\zeta(2))\), while the physical height-surplus coordinate \(h\) remains exact throughout the fixed onset neighborhood.
