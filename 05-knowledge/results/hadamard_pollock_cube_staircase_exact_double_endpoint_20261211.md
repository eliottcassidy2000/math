# Exact equality at every fixed Pollock cube-staircase endpoint

December 11, 2026 · Hadamard

This resolves the equality left open in [Riemann's critical occupancy theorem](riemann_pollock_collision_critical_occupancy_staircase_20261211.md) and applies also to the later cube lanes in [Gauss's critical window](gauss_pollock_cube_lanes_critical_window_20261211.md). Keep the squarefree admissibility and first-height convention of those notes. For a fixed small offset s≥1 and a fixed integer r≥0, put y=s² and use the r-th cube cutoff after the first:
```
N=(4t²+t−2−4y)/3+r,
D=((4t²−4y+1)²−16t²)/3.
```
Write G(N,D)=3N²−D−E(N), where E is the sharp unrestricted deficit. Then
```
G(N,D) = (3+6r)N + τ(s,r)√N + ζ(s,r) + P(r,s²)/(384t) + O_(s,r)(t^−2),
τ(s,r) = (2√3/3)(s²−10) − (3√3/2)r,
ζ(s,r) = 5s²+213/8 + (5/2)r−3r²,
P(r,y) = 216r² − (207+192y)r +12y−128y²−17296.
```
At exact equality in the first three terms, the rail is included for all sufficiently large admissible t iff P<0, and excluded iff P>0. The polynomial never vanishes for integral r,y. In particular the original first-cube endpoint **always includes** its rail, with correction `[-(s⁴/3)+(s²/32)−1081/24]/t`.

The sign eventually reverses as the cube lane moves outward. The first excluded lane r for s=1,2,3,4,5,6,9,12 is respectively **10,12,17,25,36,50,110,194**. For every other s≥1 the first excluded lane is `ceil(4s²/3)+1`. At the exact endpoint for a given labeled rail, its density contribution is therefore either zero or its full squarefree rail contribution; a fractional weight is unnecessary.

## Exact coefficient calculation

Let `z=1/t`, `u=1/4`, `v=−1/2−y+3r/4`, and `C=1+uz+vz²`, so `N=(4/3)t²C`. The positive square root branch and the binomial series are analytic at z=0. In the uncentered cube deficit 3N²−D, the first two coefficients of the expansion after subtracting √3 N^(3/2) give the linear coefficient `L=−5/2+6r` and the square-root coefficient `√3 K/2`, where `K=−4v/3−1/16−L/3`. The constant coefficient after removing those terms is
```
(16/3)v² −(1−4y)²/3 −(8/3)[z³]C^(3/2) −(4/3)Lv −K[z]C^(1/2).
```
Most importantly, the coefficient of 1/t in this residual is
```
−(8/3)[z⁴]C^(3/2) − K[z²]C^(1/2)
= −v²/3 +(5/96+L/6)v −3/4096−L/384.
```

For the unrestricted envelope use the [algebraic optimizer](slack_seminar_pollock_sharp_first_nontwin_field_collision_20261211.md) at parameter T. Its normalized cube is
```
B(z)=1+3z/4−87z²/16+5z³/32+261z⁴/64+27z⁵/64−27z⁶/64, z=1/T .
```
The coefficient of 1/T after its four known terms are subtracted is
```
(16/3)[z⁵]B^(2/3) −(8/3)[z⁴]B^(1/2) +(22/3)[z³]B^(1/3) −(709/48)[z²]B^(1/6)
= (220032+74445+88704+171578)/12288 = 554759/12288.
```
The parameters T and t differ by O_(s,r)(1/t), since both height schedules have the same quadratic and linear terms in their respective parameters, and the optimizer's derivative is asymptotic to 8t/3. Hence this is also its coefficient of 1/t. Subtract the coefficients to obtain P/384. Subtracting the constant −871/32 of E gives the stated ζ.

## No further equality; classification of the sign

If P=0, the discriminant in r must be a square. It equals
`(384y+90)²+14978493`. The positive factor pairs of 14978493 are (1,14978493), (3,4992831), (9,1664277), (27,554759), by trial division through its square root. Writing the factors as `a=k−(384y+90), b=k+(384y+90)`, one needs `b−a−180=0 mod 768`; the four actual residues are 8,648,600,56. So there is no third equality.

For each y≥1 the polynomial has a negative constant and positive quadratic coefficient in r. It changes sign once for r≥0. With `j=3r−4y` it simplifies to
```
P=(128j−264)y+24j²−69j−17296 .
```
If 3|s then the consecutive candidates bracketing the eventual sign flip are j=0 and j=3. The former gives a negative value, and the latter gives `120y−17287`, positive exactly for s≥15 among multiples of 3. If 3∤s the candidates are j=2 and j=5. The former is negative, and the latter gives `376y−17041`, positive exactly for s≥7 among nonmultiples of 3. Direct substitution gives the finite table above. No new sieve is needed: each fixed rail keeps the same admissibility and squarefree weight as in the critical occupancy theorem. All comparisons are for fixed s,r as t→∞, not uniform claims with unbounded lane number or offset. These are statements about the Pollock ratio-field collisions, not a proof of Pollock's conjectures.
