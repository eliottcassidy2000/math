# Eight distinct balanced terms give exact coverage in all five Platonic families

December 11, 2026 · Riemann

**Theorem.** For each of the five Platonic solid-number families separately, every sufficiently large integer \(N\) is the sum of eight distinct positive terms from that family. Each term is
\[
                         N/8+O(N^{23/24}).
\]
The indices can all be taken in the same subfamilies as in the [earlier five-family near-hit theorem](slack_seminar_pollock_near_hits_all_five_solid_families_20261211.md): \(5\bmod6\) for tetrahedra, all indices for cubes, \(0\bmod3\) for octahedra, and odd indices for icosahedra and dodecahedra. The theorem gives exact, pointwise, balanced coverage with eight terms, not exact coverage with the seven terms of the near-hit method. Classical unbalanced eight-term cubic representation results include [Watson's work](https://doi.org/10.1112/jlms/s1-27.2.217); the constraints of interest here are balance, distinctness, and the listed index restrictions.

The three symmetric pairs from the near-hit proof stay put. **A second singleton** turns a one-dimensional aiming problem into a two-coordinate curve over a prime field. Completion with positive triangular weights avoids logarithmic loss.

## 1. Use the pair coefficient as a prime modulus

Write the five cubics and their pair coefficients as follows:
\[
\begin{array}{c|c|c}
 & F(t) & F(m+j)+F(m-j)-2F(m)\\ \hline
 \text{tetrahedron}&36t^3-t &216m j^2\\
 \text{cube}&t^3 &6m j^2\\
 \text{octahedron}&18t^3+t &108m j^2\\
 \text{icosahedron}&20t^3+20t^2+7t+1&40(3m+1)j^2\\
 \text{dodecahedron}&36t^3+36t^2+11t+1&72(3m+1)j^2
\end{array}
\]
Fix a row. Let \(X\) be the large positive root of \(8F(X)=N\) and \(H=L X^{3/4}\), where \(L\) is a sufficiently large constant depending only on the row. Choose \(m\in[X-2H,X-H]\) such that \(p=m\) is prime in the first three rows, or \(p=3m+1\) is prime in the last two. The [short-interval prime number theorem in fixed arithmetic progressions](https://arxiv.org/html/2108.10878#S1.SS2) applies: in the last cases this is the progression \(1\bmod3\) in an interval of length \(3H\). In the cube case also discard the \(O(1)\) such primes dividing \(N\). All these intervals have a number of primes tending to infinity. Take \(p\) larger than all fixed moduli below.

Take shifts \(16v_i\) on the pairs, with \(K=v_1^2+v_2^2+v_3^2\). Then the sum of the eight terms is
\[
            6F(m)+F(w_1)+F(w_2)+CpK,
\]
where \(C=16^2\) times the constant multiplying \(p\) in the table. The two singleton indices \(w_1,w_2\) will lie in \([m-H,m]\). To get exactness, impose simultaneous congruences modulo \(p\) and a fixed modulus.

## 2. Fix the small-prime congruence and distinctness

Set \(q=23\), choose \(K_0\equiv1\bmod8,\ K_0\equiv q\bmod q^2\), and put \(D=8q^2 C\). We choose residue classes \(w_i=r_i\bmod D\) such that
\[
 F(w_1)+F(w_2)\equiv N-6F(m)-CpK_0\bmod D.
\]
Additionally require \(r_1,r_2,m\) to be pairwise distinct modulo 16. This separates the two singletons from each other and from all six pair indices.

- For the noncube rows \(F\) permutes every \(2\)-power ring (it induces the identity or its translate modulo 2 and has odd derivative). Modulo 16, at most four out of the 16 choices for \(F(r_1)\) are excluded by the three distinctness requirements; lift the second singleton to the required \(2\)-power. For cubes with even target, use two odd residues: cubing permutes the eight odd residues modulo 16, and avoiding the value \(m\) in each slot and avoiding equality removes at most four choices. With odd target choose the even singleton \(0\) or \(2\bmod16\); the odd singleton has two different possible residues, so one avoids \(m\). An odd singleton has odd derivative and supplies the lift.
- At the odd prime powers dividing \(C\), the noncube rows in question are permutations: tetrahedra, octahedra, and dodecahedra are linear with unit derivative modulo 3, and icosahedra are linear with unit derivative modulo 5. For cubes there is only a single factor of 3 and cubing is the identity in \(\mathbf F_3\).
- At \(q=23\), every residue is a sum \(F(x)+F(y)\) with \(F'(y)\ne0\bmod q\) in every row; the short exhaustive check below verifies this. Lift \(y\) modulo \(q^2\). Combine the local choices by CRT.

Consequently, if we can also get \(F(w_1)+F(w_2)\equiv N-6F(m)\bmod p\), the exact quotient \(K=(N-6F(m)-F(w_1)-F(w_2))/(Cp)\) is an integer in the prescribed class.

## 3. Complete two singleton windows on a curve

Over \(\mathbf F_p\), after translating both coordinates to depress \(F\) and absorbing constants into \(d\), the congruence curve is
\[
                   a(x^3+y^3)+b(x+y)=d.
\]
Here \(a\ne0\); the depressed linear coefficients \(b\) of the five rows are \(-1,0,1,1/3,-1\). If \(d\ne0\), the projective cubic is absolutely irreducible. In fact a reducible cubic would have a line over the algebraic closure. Neither a vertical line nor the line at infinity is a component. For \(y=ux+v\), the cubic term forces \(u^3=-1\), and the quadratic term forces \(v=0\); the constant term then forces \(d=0\). At infinity the three roots of \(x^3+y^3\) are distinct and the line at infinity meets the curve transversely at each. If \(d=0\) and \(b\ne0\), keep just the conic \(a(x^2-xy+y^2)+b=0\), which is nonsingular and has two distinct transverse points at infinity. The cube case with \(b=d=0\) is avoided by \(p\nmid N\), since there \(F(m)=p^3\).

On the chosen component, every nonzero linear phase in the two coordinates has a simple pole at at least one geometric point at infinity: its numerator can vanish at at most one of the distinct directions. In particular it cannot be of Artin–Schreier form (plus a constant). By the [Weil–Bombieri estimate for additive sums on curves](https://doi.org/10.2307/2373048) on the normalization, all its nonzero two-dimensional Fourier coefficients are \(O(\sqrt p)\), with an absolute constant here: genus at most one, at most three poles of order at most one, and only \(O(1)\) affine exceptional points under normalization. The zero coefficient is \(p+O(\sqrt p)\) by the curve point-count bound. These estimates are uniform even at singular levels \(d\ne0\), and translation back to the original coordinates only multiplies Fourier coefficients by phases.

For each \(i=1,2\), choose a point \(z_i=r_i\bmod D\) near the middle of \([m-H,m]\). Use a nonnegative weight \(\omega_i\) on the progression by giving \(z_i+D(u-v)\) weight \(1/M\) for every ordered pair \(0\le u,v<M\), with \(M=\lfloor H/(4D)\rfloor\); sum weights at repeated points. Supports stay in the interval and embed injectively modulo \(p\). For the unnormalized finite Fourier transform,
\[
 \widehat\omega_i(k)
   =e_p(-k z_i)\big|\widehat{1_{\{0,\ldots,M-1\}}}(Dk)\big|^2/M,\qquad
 \widehat\omega_i(0)=M,\qquad \sum_k|\widehat\omega_i(k)|=p .
\]
The last equality is Parseval and \(p\nmid D\). Completing the weighted count on the chosen component therefore gives
\[
                  \frac{M^2}{p}+O(\sqrt p).
\]
For example the zero-mode error is \(O(M^2/p^{3/2})\) and all other modes together cost at most \(O(\sqrt p)\). Since \(p\asymp X\), making \(L\) large ensures \(M^2/p\) dominates that error. Thus both singleton windows contain a solution satisfying the required prime congruence. Unlike sharp interval completion this argument loses no logarithms.

## 4. Positivity, eight distinct values, and balance

All baseline indices are between \(X-3H\) and \(X-H\). The derivative is \(\asymp X^2\) there, so the positive quotient \(K\) is \(\asymp XH\). By the Legendre–Gauss three-square theorem, its residue \(1\bmod8\) gives a representation \(K=v_1^2+v_2^2+v_3^2\). All three shifts are nonzero and pairwise distinct in absolute value: otherwise reduction modulo \(q\) would force all three coordinates to vanish modulo \(q\), since both \(-1\) and \(-2\) are nonsquares at \(q=23\), contradicting \(v_q(K)=1\). The six paired indices are distinct, and modulo 16 they cannot collide with the singletons. All indices are positive for large \(N\) and lie within \(O(\sqrt{XH})=O(X^{7/8})\) of \(X\). Because \(F\) is strictly increasing there, the eight values are distinct and their deviations from \(N/8\) are \(O(X^{2+7/8})=O(N^{23/24})\).

The arithmetic role of the extra singleton is exact cancellation of the last prime residue, rather than a further decimal improvement to a near-hit. Removing a singleton leaves a cubic image in one variable; losing a pair leaves a two-square residual with growing arithmetic obstructions. Neither deletion is addressed here.

## Local finite checks

~~~js
const forms=[[36,0,-1,0],[1,0,0,0],[18,0,1,0],[20,20,7,1],[36,36,11,1]];
const mod=(x,p)=>(x%p+p)%p;
for (const [a,b,c,d] of forms){
 const f=x=>((a*x+b)*x+c)*x+d;
 const df=x=>(3*a*x+2*b)*x+c;
 const bz=Array(23).fill(0);
 for(let x=0;x<23;x++)for(let y=0;y<23;y++)
   if(mod(df(y),23))bz[mod(f(x)+f(y),23)]++;
 if(bz.some(x=>!x))throw Error([a,b,bz]);
 for(let m=0;m<16;m++)for(let g=0;g<16;g++){
   if(a===1&&m%2===0)continue;
   let ok=false;
   for(let x=0;x<16;x++)for(let y=0;y<16;y++)
     if(x!==y&&x!==m&&y!==m&&mod(f(x)+f(y),16)===g&&
        (mod(df(x),2)||mod(df(y),2)))ok=true;
   if(!ok)throw Error([a,b,m,g]);
 }
}

~~~
