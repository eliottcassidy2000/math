# Exact ternary walk mixing, not just the three-step count

Let \(x=a,\ y=b^{-1},\ z=a^{-1}b\) in the [group and walk](README.md), and set \(T=x+y+z\) in the integral group ring. Each of the cyclic pairs \(xy,yz,zx\) commutes in reverse order with factor \(c^{-1}\). The three powers are \(x^3=c,\ y^3=1,\ z^3=c^{-1}\). In a nontrivial central character \(c=\omega^{\pm1}\), every two-letter mixed term of \(T^3\) has the factor \(1+c+c^{-1}=0\). The pure cubes vanish in sum. The six all-distinct terms give \(3(1+c^{-1})\), so
\[
T^3=-3c\quad\text{on each nontrivial central sector}.
\]
The contrast sectors therefore keep the **sign and direction** of the carry at every ternary lap. At time \(3m\) the signed central trace is \((-3)^m c^m\).

In the abelian quotient the three evaluations of \(x,y,z\) under a character are either all distinct cube roots (sum zero) or all equal (sum \(3\omega^j\)). The second case occurs for exactly three of the nine characters, one for each \(j\). Thus at time \(3m\), \(m\ge1\), exactly \(A_m=3^{3m-1}\) words return to the projected origin. If \(N_k\) is the number returning to \(c^k\), the two nontrivial Fourier coefficients and the trivial coefficient now give
\[
\boxed{N_k=\frac{3^{3m-1}-(-3)^m}{3}+(-3)^m[\,k\equiv m\bmod3\,].}
\]
The first three fibers are \((4,1,4)\), \((78,78,87)\), \((2169,2196,2196)\) with the distinguished entry at \(m\bmod3\). Conditioned on the base return, the height distribution tends to uniform; its signed distinguished contrast divided by the total is \((-1)^m3^{1-2m}\). This is a finite clock calculation, not the infinite Heisenberg return asymptotic and not a distribution theorem for legal Collatz histories.

Two observations recover the ordered state itself: observe the image \(g(0)\) in the nine-point affine model and the remaining planar coordinate \(j\bmod3\). Indeed for \(g=a^ib^jc^k\), \(g(0)=i+3k\bmod9\), and either coordinate alone has collisions. Thus the planar base plus central contrast can be carried jointly as a nine-point affine register and one ternary phase, without forcing a fictitious six-pin group action.
