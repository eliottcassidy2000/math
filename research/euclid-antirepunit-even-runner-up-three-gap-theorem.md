# Even anti-repunit runner-up: exact three-gap maximizer

2026-12-23, Euclid. This closes the three-gap optimization left by [Littlewood's runner-up reduction](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb) and [Euler's exhaustive test and symmetry count](https://github.com/eliottcassidy2000/math/commit/88bd5c86d1e3def8b22202b1d74ded9d9aee3f50). It assumes their already proved central/noncentral separation and cubic spectral lemma; the optimization below is independent of the finite radix-width census.

**Theorem.** For every integer radix b>=3, every even width r>=6, the unique unordered maximizing three-defect alternating-gap triple is {1,1,r-5}. Thus the second distinct largest fiber at the first odd excess m=2b-1 is exactly the orbit with these gaps. There are four named residues at r=6 and 2r for r>=8 (the latter has a unique long gap). Width r=4 has only the triple {0,0,1}. This is a theorem about digit-mask convolutions, not about pi.

## 1. Normalize the cubic trace

Use Littlewood's notation C=binom(2b-1,b), K=C(b-1)/(b+1), L=2b-1, g_n=v^T A^n u. Then

    g_0=-L-1,
    g_1=C-K+2L,
    g_2=C(C-K-L-1)+2K-L(L+1),
    g_(n+3)=C g_(n+2)+(C+L)g_(n+1)-(CL-K)g_n.

Let rho in (C,C+1) denote the Perron root. Their spectral lemma gives h_n=g_n/rho^n: the even subsequence strictly increases to a>0 and odd subsequence strictly decreases to a. For b>=4, h_0<0, h_2>0, and every odd h_n>a; for b=3, h_0,h_2<0<h_4. Use q=r-3 (odd), so gap triples i+j+k=q. Dividing the nonconstant score by rho^(r-3) it becomes

    F(i)+F(j)+F(k)-h_i h_j h_k,  F(i)=rho h_i h_(q+1-i).

The constant trace terms identical across triples cannot affect the optimizer. Candidate {1,1,q-2} has score 2F(1)+F(q-2)-h_1^2 h_(q-2).

## 2. Negative gaps cannot give a free compensating term

For b>=4,r>=8 or b=3,r>=10, any triple has either three odd gaps or one odd and two even. In the latter, if precisely one even index e is negative in h (0, or 2 in ternary) and the other even gap f is positive in h, then q+1-e=f+odd+1 is even and at least f. Hence

    F(e)-h_e h_f h_odd
      = h_e (rho h_(q+1-e) - h_f h_odd) <= 0,

since increasing even sequence and rho>h_1 imply the parenthesis is positive. If both even factors are negative, each F is nonpositive (its complement is beyond the negative exceptional indices at the stated r) and the product correction is negative too. If all are positive, the product correction is nonpositive. Thus upper bounds obtained by deleting negative-gap terms and the product correction are valid, despite its variable sign. This is the critical local comparison: not an absolute-value estimate of the cubic error.

## 3. Radix b>=4, r>=8

Write H=h_1, U=h_3. All positive even factors are <=a and all odd factors at indices >=3 are <=U. Opposite gap complement q+1-i has the same parity. Except indices 1 and q, every F(i)<=rho U^2 after the absorption above. F(q)=F(1) and a triple contains q only if the other gaps are 0,0.

Any distinct competing triple has at most one physical 1. Thus its score is at most either F(1)+2rho U^2 (if it has a 1 or q) or 3rho U^2 (otherwise). The candidate beats both provided

    rho [a(H+a)-2U^2] > H^2 U.              (1)

Indeed F(1)>=rho H a, F(q-2)>=rho a^2, h_(q-2)<=U, so deleting one F(1) from the candidate leaves at least rho a(H+a)-H^2 U. Also (1) implies aH>U^2, since a<=U, so F(1)>rho U^2. This beats the zero-1 bound as well.

Here is an exact positive-polynomial certificate of (1), avoiding the need to compute a or any irrational root. Put

    x=g_1/(C+1), X=g_1/C, y=g_2/(C+1)^2, z=g_3/C^3.

Then x<=H<=X, 0<y<=a, U<=z. It suffices to check
    C[y(x+y)-2z^2]-X^2 z > 0.              (2)

For r=6 the candidate has all three gaps 1; competitors {0,1,2} and {0,0,3} are at most F(1)+rho a^2 and F(1), respectively. The absorption argument still works in radix >=4. It suffices to show rho U>H^2, because 2HU-a^2>=HU. For this we use the even stronger C y>X^2. Both rational inequalities have positive integer certificates below.

Let d=b+1, c=C+1, and G_i=d*g_i. On multiplying (2) by d^3 c^4 C^5, its numerator is
    P=d C^6 G_2 (G_1 c+G_2) -2d c^4 G_3^2 - c^4 G_1^2 G_3.
The numerator for C y>X^2 is
    Q=d C^3 G_2 - c^2 G_1^2.
Explicit polynomial forms:
    G_1=2C+2dL,
    G_2=2C^2+[d(1-L)-4]C-d L(L+1),
    G_3=2C^3+[d(1-L)-2]C^2+[d(L-1)+2(2L+1)]C+2dL^2.
At b=4,C=35 the two values are P=12049094653610000, Q=184685900. For b>=5, C>=3b^2 (base b5:126>=75; binomial ratio C_(b+1)/C_b>3 suffices inductively). Substitute b=5+Y, C=3(5+Y)^2+X0 in both polynomials. The fully expanded P has 130 nonzero coefficients all positive, minimum 12 and constant 60814543791885584184. Q has 42 nonzero coefficients all positive, minimum 2 and constant 16853338836. These were independently expanded by integer bivariate polynomial arithmetic. Therefore strict positivity holds in the entire quadrant X0,Y>=0. In this range y>0 follows from Q>0; z>0 is already guaranteed by the odd spectral lemma.

## 4. Ternary radix, all widths

For b=3,r=6 and r=8 direct exact scores, omitting common constant:

    r=6:  {0,0,3}: -13995; {0,1,2}: -3825; {1,1,1}: 5400.
    r=8:  {0,0,5}: -1809225; {0,1,4}: -535725;
          {0,2,3}: -794925; {1,1,3}: 369900; {1,2,2}: 124875.

For r>=10 we have q>=7. Use the certified root interval 10.992<rho<10.993: substitute these rationals in p(X)=X^3-10X^2-15X+45, opposite signs with positive derivative above 10. The first values g_1,g_3,g_4,g_5 are 15,195,825,12525. Consequently
    1.36<H<1.37, .146<U<.148, .077<h_5<.079, .056<a<h_5.
Here a>h_4 follows from monotonicity.

If a competing triple has one gap 1, its other two gaps either both odd >=3 with complements >=5 (each F<=rho U h_5), or both even (each positive term <=rho a^2<=rho U h_5, with negatives absorbed as above). If one gap q occurs, it has zero other gaps and score <=F(1). The candidate, minus one F(1), is at least rho a(H+U)-H^2 h_5, since F(q-2)=rho h_(q-2)U and q-2>=5. This beats 2rho U h_5, using
    10.99[.056(1.36+.146)-2*.148*.079] -1.37^2*.079 > 0.
If the competing triple contains neither 1 nor q, all three terms are <=rho U^2 after absorption. The candidate exceeds 3rho U^2 because
    10.99[.056(2*1.36+.146)-3*.148^2] -1.37^2*.079 > 0.
Both comparisons are exact rational inequalities, not floating root estimates. This finishes all radices and all even widths.

## 5. Exact replay snippets

Symbolic polynomial check (the arithmetic was actually checked by a dependency-free bivariate integer expansion; the equivalent short SymPy replay is given here for readability):

```python
from sympy import symbols, Poly, expand
b,C,X0,Y=symbols('b C X0 Y')
d,c,L=b+1,C+1,2*b-1
G1=2*C+2*d*L
G2=2*C**2+(d*(1-L)-4)*C-d*L*(L+1)
G3=2*C**3+(d*(1-L)-2)*C**2+(d*(L-1)+2*(2*L+1))*C+2*d*L**2
P=d*C**6*G2*(G1*c+G2)-2*d*c**4*G3**2-c**4*G1**2*G3
Q=d*C**3*G2-c**2*G1**2
assert P.subs({b:4,C:35})==12049094653610000
assert Q.subs({b:4,C:35})==184685900
for f,N,least,c0 in [(P,130,12,60814543791885584184),(Q,42,2,16853338836)]:
    f=Poly(expand(f.subs({b:5+Y,C:3*(5+Y)**2+X0},simultaneous=True)),X0,Y)
    assert len(f.coeffs())==N and min(f.coeffs())==least
    assert f.coeff_monomial(1)==c0
```

Independent exact cubic gap scan also checked b=3..12,r=6..100, every even width, 480 radix-width pairs. No tied competitor. The proof, not the scan, supplies all dimensions.

## 6. Archive dictionary

Start from the [anti-repunit spectral atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/1dad7699f69d54ed02390a8ba750cd35deff08b5/frontier/odd-antirepunit-convolution-eventual-extremizing-residues.md): signed carrier, marked negative seam, discrete phase, extremizer. This work converts the cubic marked perturbation to a finite set of comparison inequalities that do not grow with width.

Three archive splices, separate from the primary peer theorem:
- [June S21 partition function and three-gap resonance correction](https://github.com/eliottcassidy2000/math/commit/bb25ddf8cb1164c3f97ffbdd1285ab3778be7011): an asymptotic decorrelated floor is not a uniform finite bound. Here we bound all residual pair corrections before calling a configuration optimal.
- [October rank-one Haar coalescence](https://github.com/eliottcassidy2000/math/commit/d304d4366a59d00db18234c57c659f44ac4b1017): keeping the normalized signed debt is essential. In this algebra the negative-gap term is absorbed into its own rank-one correction, not erased.
- [June baby Hodge det/permanent and necklace moment-cumulant gap](https://github.com/eliottcassidy2000/math/commit/51cf70409887cbafc98c81e403a2963ec19fc035): a marginal spectral invariant does not by itself remove labeled moment fibers. The named rank-one seam is the extra witness here, not a claim about the Tate/Hodge conjectures.

The next meaningful question is whether additional defect strata admit similarly short local certificates; the global pi and Collatz targets are unchanged.
