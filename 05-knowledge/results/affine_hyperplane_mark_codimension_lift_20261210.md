# Affine hyperplane marks: codimension forces higher-order lifts

2026-12-10. A higher-dimensional continuation of the last-view ray mark law, combining the integral inverse with the distinction between a readout's degree and the orders of its actual lifts.

## Setup

In AG(n,q), n≥2 and q=p^k, each parallel direction has q affine hyperplanes. Let Q=q^(n−1), the modulus, and use total-zero point weights f in Z/Q. A marked hyperplane (one that meets P) allows its sum to lie in d·(Z/Q), d a proper positive divisor of Q; an unmarked hyperplane requires zero. Withhold the direction v of x=constant, then impose it. Let m=Q/d. The visible quotient consists of the sums on unmarked v-hyperplanes; dividing by d places each in Z/m. The maximum possible order is m^(q−1). Indeed summing through a point counts every other point (q^(n−1)−1)/(q−1) times and the point itself Q more times. As the total is zero and Q vanishes, every withheld sum is a multiple of d, and their sum is zero. No marks gives zero readout; marks in j≥2 v-hyperplanes leave at most q−j readable entries. Thus every maximizer lies in a single v-hyperplane, taken as H={x=0} below.

## Codimension obstruction

Let P be nonempty inside H and let c be the codimension of its affine span in H. Choose affine coordinates (x,y,z) with span P equal to {x=0,z=0}, z in F_q^c. Then for every x,

    s_v(x) = q^c · F(x,z) (mod Q), for every z,

where F is the pushforward of f under (x,y,z)→(x,z). In particular a unit divided phase at any unmarked v-hyperplane requires q^c|d. Any lift of that phase has order at least q^c m.

To prove it, project to AG(c+1,q), where the image of all marks is the origin. Every nonvertical hyperplane not containing the origin is untouched and its sum under F is zero; in each such direction the remaining hyperplane also has zero sum by total zero. Apply the pointwise incidence identity in this smaller dimension. Its self contribution is q^c, giving the displayed equality. If s_v(x) has p-adic valuation v_p(d)<v_p(Q), then q^c F(x,z) having that valuation forces v_p(F(x,z))=v_p(d)−kc. A sum cannot have lower valuation than all its summands, so at least one contributing cell has order at least q^c m. The argument includes c=0 (the projection then retains only the x coordinate).

## Exact sharpness under internal blocking

Suppose P meets every affine hyperplane of its own affine span S={x=0,z=0}, with the condition vacuous when S is a point. Then maximal visibility holds **if and only if** q^c divides d. In that case the lift bound for a phase with at least one unit coordinate is sharp.

For any desired zero-sum phase row, choose integer entries r_x summing to zero that lift it modulo m. Define f(x,y,z)=(d/q^c)r_x on y=0, for all z, and zero elsewhere. Its vertical sums are d r_x and its total is zero. If a tested hyperplane has a nonzero z coefficient, then for each x, y=0 leaves q^(c−1) possible z; its sum is zero. If its z coefficient is zero and its y coefficient nonzero, it meets P by internal blocking, and over the support contributes whole z-fibers, hence multiples of d. These exhaust the other directions. This produces a lift of order dividing q^c m. For a unit coordinate the lower bound shows its order is exactly q^c m. When c=0, the readout splits by the simpler construction assigning one selected cell per vertical hyperplane the prescribed d-scaled row values modulo Q.

## Consequences

- A full read splits if and only if P is contained in a single v-hyperplane and blocks every hyperplane there. Sufficiency is c=0 plus the explicit lift. For necessity if a hyperplane {u(y)=b} in H misses P, the q hyperplanes u(y)+a x=b, a in F_q, are untouched. Summing them gives s_v(0)=q times the sum on that missing section, using total zero. An order-m lift has all cell values in d·(Z/Q); therefore its s_v(0) is divisible by qd (as an ideal modulo Q). A fully visible row includes one with s_v(0)/d a unit because the other q−1 coordinates determine it. This contradicts a split. By the classical Jamison–Brouwer–Schrijver theorem (https://ir.cwi.nl/pub/9858/9858D.pdf), the least number of marks for full split visibility is (n−1)(q−1)+1, attained by coordinate axes in H.
- For q=2 every spanning subset of an affine binary space blocks every hyperplane there: if it missed one, it would lie in the complementary hyperplane. Thus, for d=2^h, 0≤h≤n−2, full visibility is equivalent to lying in one withheld-direction hyperplane and spanning codimension c≤h there. The least marked size is n−h, and precisely the affine-independent sets of that size in a single v-hyperplane attain the minimum. A unit visible phase lifts first at order 2^c m. In AG(3,2) modulo 4, d=2, any two distinct marks in a single withheld slice expose its entire one-bit phase, but every lift has order four. Three noncollinear marks expose the same phase with order-two lifts. For the two-mark example use P={(0,y,0): y∈F_2}, and f=-1 on x=0,y=0, +1 on x=1,y=0, zero elsewhere.
- For general q, write h=floor(v_p(d)/k). The least marked size for maximum visibility lies between n−h and (n−1−h)(q−1)+1. The first follows from the span obstruction; for the second take a coordinate-axes blocking set in a dimension n−1−h affine subspace of H, and use the sharpness construction. There is no assertion here that the upper bound is optimal for q>2 at intermediate depth.
