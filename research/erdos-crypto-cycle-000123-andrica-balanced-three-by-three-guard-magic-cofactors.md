# 000123 — a balanced 3×3 triprime trade forces a small cofactor magic square

Cycle 190/223. Independent physical number theory. Following the Pasch exclusion and Nemenyi's multiplicative Sidon veto, the first possible balanced squarefree linear triprime trade has three edges on each shore. We derive its necessary arithmetic structure, not assert it exists or is impossible.

Let P be large, H=2√P+1, and y=P^(1/4)√log P. All integers below are odd and in (P,P+H). Suppose distinct squarefree y-rough triprimes form a genuine reduced balanced three-against-three trade: product of left three equals product of right three, with all six edges distinct. Their factor hypergraph is linear. Every left edge shares each of its three factors with a right edge, and two factors cannot be shared with one edge. Thus it intersects all three right edges at distinct primes. Any factor repeated across two edges on either shore would force an extra shared incidence and prevent another required distinct factor from finding an opposite edge. Consequently the six edges are precisely row and column products of a 3×3 matrix Q=(q_ij) of nine distinct primes. This is the literal K3,3 dual of the first balanced ternary trade.

## Equal product now forces equal sum
More generally let odd triples n_i,m_i∈(P,P+H) have equal product. Write n_i=P+a_i, m_i=P+b_i and Δ for left minus right power sums of offsets. Log expansion with alternating remainder gives
|Δ S1−Δ S2/(2P)|≤H³/P².
Initially |Δ S2|≤3H², so |Δ S1|<7 for large P. For three numbers in [0,H] their centered square sum is at most 2H²/3 (convexity, maximum at an endpoint triple). Therefore |Δ S2|≤2H²/3+2H|Δ S1|≤2H²/3+14H. Substitute again:
|Δ S1|≤H²/(3P)+7H/P+H³/P²→4/3<2.
The sum difference of two odd triples is an even integer, hence is exactly zero. This uses the narrow square-root interval, not only equality of products.

Denote the row and column product triples by r_i and c_j, their common sum S and common product N. Let E_r,E_c be second elementary symmetric sums and Δ=E_c−E_r. Then Δ≠0 because otherwise the two monic cubics coincide and the multisets equal. Center them at μ=S/3; zero-sum centered triples of range ≤H have product magnitude ≤2H³/27 (two same-sign terms have sum bounded by 2H/3, AM–GM). Equal products give
|Δ|≤4H³/(27μ)<(32/27+o(1))√P.
Thus Δ is a small nonzero integer despite the enormous original products.

## A new integral 3×3 receipt
Let d_ij=(r_i−c_j)/q_ij. All d_ij are nonzero even integers, and |d_ij|<H/y<y. Define P_r(z)=z³−Sz²+E_r z−N and P_c=P_r+Δ z. Since P_c(r_i)=Δ r_i, the entire row of the small cofactor matrix satisfies
∏_j d_ij=Δ.
Likewise ∏_i(r_i−c_j)=−P_r(c_j)=Δ c_j, so ∏_i d_ij=Δ. This is an exact signed multiplicative magic square in *small* cofactors: six equal products, all ≤(32/27+o(1))√P. Its product is the resultant quotient Res(P_r,P_c)/N=Δ³. In particular Δ is divisible by 8 and all its prime factors are <y, hence gcd(Δ,N)=1. Every original large prime guard disappears from this second register, but all nine remain in the additive relations q_ij d_ij=r_i−c_j.

If Δ>0 and both triples sorted, cubic signs force c₁<r₁<r₂<c₂<c₃<r₃. Indeed P_c(r_i)>0 puts r_i in (c₁,c₂) or (c₃,∞); P_r(c_j)<0 puts c_j in (0,r₁) or (r₂,r₃). Equal sums exclude one whole shore lying above the other, giving the stated order. For Δ<0 transpose the roles. The normalized sign matrix is therefore (+++ only for last row, first column all positive, the upper right 2×2 all negative). This is much stricter than an arbitrary six-edge balanced incidence circuit.

## Scope and joins
This is an exact necessary condition for the first balanced trade, not a claim it cannot occur. Littlewood's good-interval star abundance cautions that even eliminating certain configurations throughout the factor grid is not itself an Andrica proof. We need a coverage obstruction, not merely a large guard count.

* [Marked magic-square splice survey](../05-knowledge/results/magic_square_marked_splice_20261206/SURVEY.md): a common cell bank supporting several equations is different from separately solving its row and column marginals.
* [Wild three-center Smith profile](./witt-wild-three-center-midpoint-smith-profile.md): an integral residue/valuation layer survives after passing to a common polynomial quantity; here the resultant displays the new smooth quotient.
* [Primitive remainder reduces Smith rank](./absolute-shtuka-primitive-remainder-reduces-smith-rank.md): P_c−P_r=Δ z is a literal degree-one remainder of two cubic records.
* Kaczynski's K₂,₃ fused-port arithmetic graph and Fermat's factor-star selector both retain named overlap edges. Here K₃,₃ is the physical trade and the second cofactor square is a compulsory extra register, independent of graph isomorphism.
