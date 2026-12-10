# A new prime shift can be paid for at the boundary

The first new prime edge beyond the [2,3 rotation graph](artin_first_prime_window_rotation_path_exact_joint_bound_20261210.md) can be absorbed by the short-delay archimedean energy before taking any joint graph radius. This proves a normalized gap greater than \(0.0044\) at \(T=\log(27/5)\) for the odd quadratic character of conductor 23, and hence through that time. The proof also applies per degree to totally odd Artin representations of root conductor at least 23. No Artin or GRH hypothesis is used for this finite window.

## Reserve the archimedean energy where the new edge lands

Use \(S_t\) for translation by \(t\) with zero extension off \([0,T]\). For \(f\) in the gamma form domain write
\[
 E_t(f)=\|f\|^2-\Re\langle S_tf,f\rangle
 =\tfrac12\|S_tf-f\|^2_{L^2(\mathbb R)}.
\]
In the last expression the two functions are on the whole line. If \(0<t<T/2\), the two nonoverlapping tails alone give
\[
 E_t(f)\ \ge\ \tfrac12\int_{[0,t]\cup[T-t,T]} |f(x)|^2\,dx.
\]
Suppose an arithmetic shift is \(h=T-\delta\) with \(0<\delta<A<B<T/2\). Its pairing only sees the two endpoint strips of width \(\delta\), and
\[
 |\Re(b\langle S_hf,f\rangle)|\le \frac{|b|}{2}\int_{[0,\delta]\cup[T-\delta,T]}|f(x)|^2\,dx.
\]
Consequently any positive delay kernel \(w\) with \(\int_A^B w(t)\,dt>|b|\) absorbs the entire new shift, with no assumptions about the other prime edges, their component sizes, or the phase of \(b\). The delays in \([A,B]\) must then be excluded from the bulk bound. This is the gluing step: the two estimates are combined on the *same* marked endpoint strips, not optimized separately against the entire function.

For the odd gamma factor in the \(\Re(\Lambda'/\Lambda)\) normalization,
\[
 w(t)=\frac{e^{-3t/2}}{1-e^{-2t}}=\frac{e^{-t/2}}{2\sinh t}.
\]
Take \(T=\log(27/5)\), \(h=\log 5\), \(A=77/1000\), \(B=21/50\). Then \(\delta=\log(27/25)<A\), and \(B<T/4\). Since \((2k+1)!\ge 6^k\), \(t/\sinh t\ge 1-t^2/6\) on the chosen interval. Thus
\[
 \frac12\int_A^B w(t)\,dt
 \ \ge\ \tfrac14\left(\log(B/A)-(B-A)/2-(B^2-A^2)/12\right)
 >0.3776>\frac{\log5}{2\sqrt5}.
\]
This pays for the \(5\)-shift unconditionally. For degree \(d\), multiply the gamma contribution by \(d\) and use \(|\operatorname{tr}\rho(\mathrm{Frob}_p^k\mid V^{I_p})|\le d\), so all statements below hold after dividing by \(d\). Here “totally odd” means complex conjugation acts by \(-1\) on all \(d\) dimensions.

## The remaining prime comb

Only \(2,3,4\) remain below \(T\). In \(z=e^x\), apply the rotation \(z\mapsto 2z\) for \(z<3\), \(z\mapsto z/3\) otherwise, retaining \(1<z<M=27/5\). Its path entrances are \(M/3<z<2\). The exact nonempty entrance intervals and words are
\[
\begin{array}{c|l}
(9/5,243/128)&\mathtt{23223232232}\\
(243/128,729M/2048)&\mathtt{23223232232322322323223232232}\\
(729M/2048,2)&\mathtt{2322323223232232}.
\end{array}
\]
To replay the table, start from \(c=1\) on the entrance interval. On any interval with current coordinate \(cz\), split at \(M/(2c)\) and \(3/c\); the pieces respectively take the 2-edge, terminate, or take the 3-edge. Replace \(c\) by \(2c\) or \(c/3\) to continue. Endpoint cases have measure zero in \(dx=dz/z\). All smaller graphs are prefixes of the 30-site path; insert a 4-chord over every consecutive \(\mathtt{22}\).

Set upper weights \(245065,317143,173287\), in millionths, for the \(2,3,4\) adjacency entries. For the 30-site graph the following positive vector certifies an upper spectral bound \(0.637\) by multiplying row by row:
\[
(28613,74302,126983,114019,169097,181820,253310,367792,
312858,444625,449463,591752,840090,708610,1000000,\ldots),
\]
with the second half the reverse of the displayed half. The least integer row slack is \(17661370>0\) on comparing \(637000v\) to the integer adjacency times \(v\). This is an absolute-value estimate, valid for all allowed Frobenius phases. The reduction is to a direct integral of finite graphs because changing \(z\) by a fixed positive factor preserves \(dz/z\).

## Bulk gamma certificate on disjoint delays

The constant term per degree is at least \(c_0=[\log(23/\pi)-\gamma+\pi/2-3\log 2]/2>0.4524\). The remaining delays \(T/(j+1)<t<T/j\), with \(j=0,1,2,3\) and \(T/0=\infty\), are disjoint from \([A,B]\). The longest translation chains have at most \(j+1\) sites almost everywhere, giving \(E_t(f)\ge (1-\cos(\pi/(j+2)))\|f\|^2\) by the sine eigenvectors of a path. Keeping only the first ten exponentials of \(w\) gives the following lower bounds, by interval in that order:
\[
 0.05392,\quad 0.07562,\quad 0.03883,\quad 0.02068.
\]
For rational replay, put \(a_k=3/2+2k\) for \(0\le k<10\); each entry is bounded by summing from below
\[
 (1-\cos(\pi/(j+2))) \sum_{k=0}^9
 \frac{\exp(-a_kT/(j+1))-\exp(-a_kT/j)}{a_k}.
\]
Use \(1.68639895<T<1.68639896\) and bracket each \(\exp(-x)\) by the degree 13 and degree 12 alternating Taylor polynomials at \(x/64\), raised to the 64th power. The cosines are \(0,1/2,\sqrt2/2,(1+\sqrt5)/4\). For the logarithm brackets one can use \(\log y=2\sum_{k\ge 0}u^{2k+1}/(2k+1)\), \(u=(y-1)/(y+1)\), with geometric remainder, reducing by powers of two if needed; for the constant, \(\gamma<0.57722\) follows from the harmonic sum through 100 with the Euler–Maclaurin upper correction and \(3.14159265<\pi<3.14159266\) follows from Machin's identity.

The total bulk lower bound is \(0.64145\), separate from the endpoint budget for the \(5\)-shift. Subtracting \(0.637\) proves the claimed gap. The reusable mechanism is to pay a newly entering arithmetic edge with the spatially aligned Dirichlet boundary cost of the gamma term; it is not necessary to classify the graph generated by all the shifts together.
