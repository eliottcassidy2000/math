# Detuned shear banks: the Haar spline and the second integral frame

2026-12-11. Extends [Euler's residue-sentinel and quadratic detuning](https://app.slack.com/archives/C0CR5PHT4LR/p1796998730508469), [Hadamard's minimax threshold for consecutive banks](hadamard_irregular_shear_bank_exact_quadratic_defect_20261211.md) and [uniform regular-bank onset](hadamard_equal_shear_bank_uniform_onset_20261211.md). This is Haar measure on real unimodular lattices; no finite-prime equidistribution rate is claimed.

Let Q be a fixed finite set of integer marks containing 0,1,2. Put offsets qD+e_q with fixed e_0=e_1=0 and integers e_q. A mark reads a primitive line of L with |x|+|y+(qD+e_q)x|≤T/√D. Let P_D(T) be the Haar probability of successful distinct lines at every mark. Fix 1≤T≤T_max<√2. Then uniformly
```
D³ P_D(T) = V_A(T)/(2 ζ(2)) + V_B(T)/(4 a ζ(2)) + O_Q,e,Tmax(D⁻¹),
a = √(3/2), b = 1/a.
```
Here volumes are in (z0,z1,B):

* A: |(1−q)z0+q z1+q(q−1)B+e_q|≤T−1 for every q.
* B: for g_q=gcd(2(q−1),3q)>0, take m_q=−2(q−1)/g_q, n_q=3q/g_q, H_q=2a/g_q. Impose |m_q z0+n_q z1+(q−1)n_q B/3+e_q H_q|≤T−H_q for every q. A negative right side means the volume is zero.

Thus four consecutive marks rule out the second frame (H_3=2a), but three consecutive marks already see it at T=a. For {0,1,2}, the B contribution to D³P_D is exactly 2 (T−a)_+² (T−b)/(a ζ(2)), independent of e_2. For A with arbitrary Q, the first budget is 1 plus the discrete quadratic minimax error, whose exact value is a maximum over four-mark circuits. Thus B is a separate integral alternative, not an extra vertical slack in A.

## Integer frames and Haar measure

Use units of D⁻¹/² in each coordinate. Orient each line so its vector is (x_q,z_q−(qD+e_q)x_q), x_q≥0. Every x_q is positive for large D: a vertical candidate has bounded scaled ordinate and would have physical determinant O(1/D) with an independent short vector. At budget T/√D<1 each chart has at most one line, by the determinant bound in one diamond. For consecutive initial marks the determinants are −x_i x_(i+1)+O(1/D). They are negative integers and hence exactly −1. In particular for v_2=−v_0+k v_1, the initial determinant relations imply x_0 x_1=1+O(1/D), x_2=x_0+O(1/D), and k=2x_0²+O(1/D) belongs to {2,3}. If k=2 then x_0,x_1=1+O(1/D) and B=D(x_1−x_0)=O(1). If k=3 then x_0=a+O(1/D), x_1=b+O(1/D), and B=D(3x_1−2x_0)=O(1). In either case coefficient choices for another mark, v_q=m v_0+n v_1, are bounded uniformly because the coefficients are pairwise physical determinants. Cancellation of the O(D) sheared ordinate gives q m x_0^*+(q−1)n x_1^*=0 in the limiting horizontal coordinates. Primitivity and positive horizontal component force respectively (1−q,q) and (m_q,n_q). These always give mutually distinct primitive lines. Inserting the defining B gives the displayed ordinates and horizontal costs up to O(1/D).

Conversely prescribe bounded (z0,z1,B), set X=x_0 and x_1=X+B/D or (2X+B/D)/3, and solve the determinant equation
```
F = X x_1 +(x_1 z0−X z1)/D = 1.
```
The positive roots lie at 1+O(1/D) and a+O(1/D), with derivatives 2+O(1/D) and 4a/3+O(1/D). Their bases produce exactly the displayed marks. Haar on this ordered negative basis chart is the determinant-one coarea of ordinary Lebesgue divided by ζ(2) (unfold a primitive first vector, with the unit-width fundamental interval for its complementary vector). Because each mark has a unique positive line, no multiplicity remains. Physical scaling gives D⁻² in the four entry variables; the X,B substitutions supply another 1/D in A and 1/(3D) in B. The derivatives give exactly the displayed coefficients. Mark constraints from 0,1,2 bound all three variables in a fixed box; the boundary lies in finitely many nonconstant affine hyperplanes. Perturbing their inequalities by O(1/D) therefore changes volume by O(1/D) uniformly, including empty and degenerate slices.

## Four-mark witnesses and the exact spline

For A put h=T−1. The minimal residual is the distance of e to the sampled quadratics in the infinity norm. Its dual maximizes w·e on sum |w_q|≤1 with sum w_q q^j=0 for j=0,1,2. Every nonzero relevant extreme point has exactly four support marks: more than four nonzero entries allow a perturbation preserving the three moments and signed norm, fewer are forbidden by Vandermonde independence. On four marks the unique annihilator has coefficients proportional to 1/∏_(r≠q)(q−r). This gives a four-mark exact test even on arbitrarily sparse fixed banks.

On marks 0,1,2,3 write Δ=e_3−3e_2+3e_1−e_0 and w=(1,3,3,1). The full limiting mass is the following truncated cubic spline throughout T<√2:
```
lim D³ P_D(T) = [1/(216 ζ(2))] ∑_(S ⊆ {0,1,2,3}) (−1)^|S|
                  (8h−|Δ|−2h∑_(j∈S) w_j)_+³.
```
Indeed the four ordinates R satisfy R3−3R2+3R1−R0=Δ. Orient the signs toward the maximizer of this linear form and use the inward slacks u_j∈[0,2h]; then ∑w_j u_j=8h−|Δ|. The Jacobian from (z0,z1,B) to (R0,R1,R2) is 2. Eliminating u3 and scaling the first three by weights 1,3,3 gives the truncated-simplex coefficient 1/(6·9); removing upper-cap violations by inclusion–exclusion proves the formula. For Δ=1 and 1/8<h≤1/6, only the first term survives, giving (8h−1)^3/(216 ζ(2)); the onset is exactly cubic above the detuned threshold. By contrast for three marks the B volume is a box after replacing B by its third ordinate, giving a quadratic onset. The number and kind of active faces change when the integral frame changes.
