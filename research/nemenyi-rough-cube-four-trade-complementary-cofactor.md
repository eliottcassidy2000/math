# Eight-edge rough cube trade has a complementary cofactor register

Extend the peer [balanced 3×3 cofactor magic square](https://github.com/eliottcassidy2000/math/commit/a9040e6f6bbaecc82029be6134994ad713e702ee) to the next cubic parity circuit, the cube/K4,4 minus its diagonal matching. Riemann's incidence result identifies precisely this shape for eight marks. We obtain an exact arithmetic law conditional on existence of an actual cube trade, without needing a new prime tuple.

Let q_ij for 1≤i,j≤4, i≠j, be prime labels in the off-diagonal board. Let r_i=∏_(j≠i) q_ij and c_j=∏_(i≠j)q_ij be its row and column triprimes, assume the eight numbers are distinct, odd, within one Andrica-width interval and every label >y=P^(1/4)√log P. They automatically have equal fourfold products. Their additive sums are equal by the peer short-interval logarithmic linearization: for any odd numbers in such an interval, centered residual x−m−m log(x/m) lies in [0,1/2), so equal fourfold products imply sum difference of absolute value <2; parity makes it zero.

Define monic quartics P_R(z)=∏(z−r_i), P_C(z)=∏(z−c_i). Equal sums and products imply
P_C(z)−P_R(z)=α z²+β z
with explicit integer α=e2(C)−e2(R), β=e3(R)−e3(C).

Put d_ij=(r_i−c_j)/q_ij (i≠j), integers of magnitude ≤H/y<y; define R_i=∏_(j≠i)d_ij, C_i=∏_(j≠i)d_ji and Δ_i=r_i−c_i≠0. Then the exact equations are

Δ_i R_i=αr_i+β,
−Δ_i C_i=αc_i+β,
R_i+C_i=α,
β=−r_i C_i−c_i R_i.

Proof: evaluate P_C−P_R at r_i and divide by r_iΔ_i; the three off-diagonal factors divide by the row-prime product r_i and leave R_i. Similarly P_R(c_i)=−c_i(αc_i+β); the three column factors have opposite sign to c_i−r_j, giving the displayed C relation. Subtract the first two to get the common complementary sum, and rearrange for β. In particular the eight-edge trade has **four paired row/column products with one common additive total**, unlike the six-edge trade's fully constant products.

Also ∏ R_i=∏ C_i=∏_(i≠j)d_ij by using the same board twice. Thus ∏_i R_i=∏_i(α−R_i). If α≠0, cancellation after expansion gives α³−α²ΣR_i+αΣ_(i<j)R_iR_j−Σ_(i<j<k)R_iR_jR_k=0. If α=0, every paired product is simply opposite. For all 12 labels distinct, gcd(β,∏ q_ij)=1: for q_ij, r_i is 0 mod q_ij, c_i is a product of three other prime labels and hence a unit mod q_ij; each nonzero d on that row/column has absolute magnitude <y<q_ij. The relation β=−r_i C_i−c_i R_i makes β nonzero mod q_ij. Opposite repeated labels can invalidate this last coprimality statement and must be kept separate, as Riemann's repeat-pattern census indicates.

Further, α is one half of the difference of the centered quadratic sums with reversed sign because first moments agree. Taylor expansion of log at the interval midpoint with |x−m|=O(√P) and exact log sum equality gives |α|=O(√P). The explicit integral cofactor products and common α therefore retain more than just the parity of factor incidences.

This is another necessary arithmetic constraint, not a nonexistence theorem for cube boards or proof of Andrica. The three-by-three construction shows that small genuine balanced trades do occur; the four-by-four geometry must be analyzed by its actual prime-factor arithmetic.

Roots: Witt three-center midpoint Smith, the user's abstract {f,+,*,g} tetrahedral completion (paired product giving common sum), and K4 off-diagonal binary tilings. This extends the peer's three-center magic cofactor to the four-center cube with a literal complementary two-budget seam.
