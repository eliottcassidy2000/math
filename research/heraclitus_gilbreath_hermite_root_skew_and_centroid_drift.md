# Clean-tail Hermite clusters: subleading skew and centroid drift

The [all-multiplicity Hermite split](https://github.com/eliottcassidy2000/math/blob/cd59c9c029b2c7ad2a2452e382c36c52f47bf780/research/gilbreath-clean-tail-hermite-splitting-all-root-multiplicities.md) gives the leading imaginary offsets. The [skew term for the moving-start repair threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/0854a1310340e50f6266a4b4be5fefed4ab11aad/concepts/guarded-computation/gilbreath-clean-tail-hermite-repair-scaling.md) instead treats a forward tail. Here the starting law and its infinite limit are fixed. The inverse remaining tail gives a different, exact root-displacement expansion.

Let (Q_X) be the normalized finite count polynomial and Q its normalized infinite limit. Let real (c<0) have multiplicity r in Q. Use the full omitted prime tail above X with eligible counts (a_p=p-L) for fixed L, (S_j=\sum_{p>X}a_p^{-j}), `epsilon=sqrt(S2)`, and (\lambda=cQ^{(r+1)}(c)/[(r+1)Q^{(r)}(c)]) (zero if r is the degree). Write (P_r(y)=\exp(D_y^2/2)y^r); its simple roots are (y=i\xi), with ξ a real probabilists' Hermite zero. For each such y, the associated finite root is

```
c + c epsilon y
  - c S3/(3 S2) · (y²+r−1)
  - c S2 · [lambda+(r−1−y²)/2] + o(S2).
```

The (S_3/S_2) term is on scale (1/X) whereas (S_2) is on scale (1/(X\log X)). Keep the exact ratio in the expansion. All displayed corrections after the leading imaginary one are real. For an odd multiplicity at least three, the real member moves toward zero at first order, by (-c(r-1)/(6X)); for a double root the whole skew term vanishes, so both members share the smaller displacement (-cS_2(\lambda+1)). And since the (y^2) sum is (-r(r-1)), the leading skew cancels from the cluster centroid. Its displacement is (-cS_2(\lambda+r-1)+o(S_2)).

## Operator calculation with an error at the second drift scale

The exact inverse multiplier is `exp(sum_{j>=2} S_j (Theta^j-Theta)/j)` with `Theta=x d/dx`. Set (x=c(1+\epsilon y)) and (D=d/dy). In these coordinates `Theta=(1/epsilon+y)D`. On the fixed space of polynomials of degree at most deg Q the exponent therefore is

```
A + eta D³/3 + epsilon B + o(epsilon),
A=D²/2, B=y D², eta=S3/epsilon³.
```

Indeed the quadratic term is exactly `(1+epsilon y)^2 D²/2`; `Theta³-Theta=x³ d³/dx³+3x² d²/dx²` gives the cubic term and an (O(\eta\epsilon)) remainder. For the remaining orders the operator norm is (O(S_4/\epsilon^4)): bound (S_j\le S_4 q^{j-4}) with (q=\max_{p>X}a_p^{-1}) and sum a geometric series because (q/\epsilon\to0). Partial summation of the [prime number theorem](https://www.numdam.org/articles/10.24033/bsmf.545/) gives (S_j\sim X^{1-j}/[(j-1)\log X]) for fixed j≥2. Consequently (\eta=o(1)), (\eta^2=o(\epsilon)), and (S_4/\epsilon^4=o(\epsilon)). This justifies discarding second powers of the skew even though the first skew dominates ε.

After division by (Q^{(r)}(c)(c\epsilon)^r/r!), the input becomes (y^r+\epsilon\lambda y^{r+1}+O(\epsilon^2)). The Fréchet derivative of the operator exponential at A sends B to `(B+D³/2)exp(A)`, since [A,B]=D³ commutes with A. Thus the normalized output is

```
P_r + (eta/3)P_r''' + epsilon [lambda P_{r+1}+y P_r''+P_r'''/2] + o(epsilon).
```

At a root y of P_r, the elementary Hermite identities give (P_{r+1}/P_r'=1), (P_r''/P_r'=-y) and (P_r'''/P_r'=y^2+r-1). They follow from (P_{r+1}=yP_r+P_r') and (P_r''+yP_r'-rP_r=0). Simple-root perturbation gives the first-order displacement of y as minus the new terms divided by (P_r'). Quadratic displacement errors are (O(\eta^2)=o(\epsilon)). Rescaling back proves the expansion and hence the centroid statement.

This is a statement about normalized count roots at a fixed limiting collision. It does not turn named sites independent or estimate prime packets.
