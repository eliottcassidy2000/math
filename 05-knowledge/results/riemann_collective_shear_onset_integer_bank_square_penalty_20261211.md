# The collective shear onset has a finite arithmetic gap of order k²T

The [Haar split law](https://github.com/eliottcassidy2000/math/blob/e95a1519e6adcf0580c810a33e8905074f346010/05-knowledge/results/hadamard_equal_shear_bank_simultaneous_pencil_split_20261211.md) for offsets 0,D,…,(k−1)D permits a first all-distinct configuration at normalized width 1/√D. That threshold cannot be attained by the integer slope lattices at large finite width. The first-coordinate primitive projection forces a nonzero horizontal step, and its effect accumulates quadratically over the bank.

Let D≥2 and k=s+1≥2. At modulus n let all k slopes m+jD be units, and assume each has a distinct qualifying pencil of integer width at most T. Put Γ=DT²−n. As T→∞, for every fixed D,k,

    Γ ≥ T · max{ D−1, D [ (D/2) floor(s²/4)−floor(s/2) ]_+ }.

In a fixed small onset neighborhood Γ/T²<c_D this inequality holds uniformly in k (for T sufficiently large depending only on D). Conversely, for each D,k there are infinitely many integer moduli and budgets with bona fide unit slopes, all k distinct, and Γ=O_D(k²T). Thus the finite slack scale is order k²T for fixed D, not the zero slack of the continuous onset model.

## The discrete curvature obstruction

Choose each short vector in the common unsheared lattice L(n,m), orienting its first coordinate x_j≥0. Write z_j=y_j+jDx_j, so |z_j|≤T−x_j. Consecutive independent rays have absolute determinant at least n, and putting the horizontal deficits a_j=T−x_j gives

    n ≤ (D−2)x_j x_(j+1) + T(x_j+x_(j+1))
      ≤ DT² − (D/2)T(a_j+a_(j+1)).

Thus all x_j=T−O_D(Γ/T) and z_j=O_D(Γ/T). For j−i=1 or 2 the unsheared determinant is −(j−i)DT²+O_D(Γ); dividing by n and using integrality gives exactly −(j−i) in a sufficiently small neighborhood, uniform in the bank length. Consecutive vectors are therefore lattice bases, and the distance-two determinant gives

    v_(j+2) = 2v_(j+1)−v_j.

In particular the integer first coordinates form an arithmetic progression. Its common step cannot be zero: two basis vectors with the same first coordinate near T>1 would make the first-coordinate projection a proper subgroup of Z, impossible for y≡m x mod n. Let δ≥1 be its absolute step and a=T−max x_j the smallest horizontal deficit. A consecutive pair with the smaller coordinate at most T−δ gives Γ≥(D−1)Tδ. The same determinant bound with both x≤T−a gives Γ≥D T a.

Reindex from the largest horizontal coordinate. At position r the horizontal deficit is a+rδ. The sheared ordinates form a quadratic with leading coefficient of magnitude Dδ, because the unsheared ordinates are affine. The discrepancy between its value at r and the linear interpolation of its endpoint values is Dδ r(s−r). Both that interpolated value and the actual value have absolute value at most a+rδ, so

    a ≥ δ[(D/2) r(s−r)−r].

Taking r=floor(s/2) proves the stated lower bound. For fixed k outside the onset neighborhood, Γ≫_D T² already implies it for large T. Within the neighborhood the same argument forces k=O_D(1+√(Γ/T)), a purely finite restriction not visible in the continuous cubic volume alone.

## An explicit family at the same scale

Take X sufficiently large and divisible by every 1+D r(r−1), r=0,…,s. Put

    n=D X(X−1)+1,     m=−D(X+s−1) mod n,
    T=X+1+D s(s−1).

At read j=s−r use horizontal coordinate X−r and sheared ordinate 1+D r(r−1). The unsheared vector is in L(n,m): subtracting m times the horizontal coordinate from its unsheared ordinate gives exactly n. These vectors are affine in j, and their consecutive determinants are −n, so they are primitive lattice vectors with distinct lines. Their widths are at most T. All shifted slopes are units: at the r-th reversed address m+jD=−D(X+r−1); n is coprime to D and reduces modulo X+r−1 to 1+D r(r−1). The latter is coprime to X+r−1 since X is divisible by it and it is 1 modulo r−1 (with r=0,1 immediate). Thus this is an actual marked gonality bank, not only an abstract determinant-n basis.

The resulting slack DT²−n is O_D(k²T). Seventy BigInt constructions across D=2,…,8 and k=2,…,11 checked every unit, width, and congruence directly.
