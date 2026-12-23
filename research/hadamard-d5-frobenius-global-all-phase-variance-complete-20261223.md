# COMPLETE unrestricted five-direction rank-two Frobenius variance, all unit-circle phases (pass 170)

Directory 000109: operational technology excluded. Independent completion of the whole sequence [boundary](https://github.com/eliottcassidy2000/math/commit/bb6c8a5e76366d0ca8e4df806dc71f52271a2f2c), [interior reduction](https://github.com/eliottcassidy2000/math/commit/318102e182b769e5f6ce7db87d853eb21b8671ef), [exact scalar frontier](https://github.com/eliottcassidy2000/math/commit/aa0e228999f0215f3eb2590c620e1bff18e86a6e). For U=alpha I+beta P, alpha and alpha+beta distinct unit eigenvalues, P complex rank-two projection on five dimensions, put B=|beta|²∈(0,4], K=9/B−2. The exact GLOBAL normalized second-principal-minor variance has THREE regimes:

1. 15/4 < B<=4: V=(9−2B)/(450−60B), duplicate-pole weighted triangle.
2. B_*<B<15/4: V=3K/[20(20K+1)], null pattern 2+2+1 (v=(.5,.5,−.5,−.5,0)).
3. 0<B<B_*: weighted orthogonal bipyramid, V=f_K(delta_*), f=9/1250+4delta/125+C delta²+8delta³/15+2delta⁴, C=10K/9+62/225; delta_* unique negative stationary root.

B_*=3.4549839234798374... (K_*=.6049325262663618...), uniquely defined by equality of formulas2,3. At B_* both shapes coexist and no others; at B=15/4 the earlier critical continuum is exact. Multiply V by |beta|^4 for total squared minor deviations. This closes the global variance objective across every admissible phase, not just two-family candidate comparison.

## Proof of the endpoint principle in all remaining interior phases

The prior two-scalar reduction is exact for K>2/5. Write h=|centered null p3|, H=h², C(H)=13/24−1/(15K)−A q_min(h)−H/(3K), A=(5K−2)/(6K)>0. Reparameterize the other scalar by y=s/sqrt(1−s²/5)>=0. Objective becomes

    F(H,y)=4K y²/75 + a²/C(H), a=1/20+y²/25−2hy/15.

Here a>=1/20−H/9>=0 (because maximum H=9/20). For h>0 optimum y is strictly in (0,5h/3), unique: put r=a/C>0, D=2K+3r, ell=y/h=5r/D from derivative. Then r satisfies

    r C(H) − H psi(r) = 1/20,
    psi(r)=ell²/25−2ell/15.

Psi strictly decreasing for ell<5/3, and C>0 on feasible chart, so LHS strictly increasing in r and determines unique minimizer. At h0=0 optimum y=0. Envelope derivative of minimized F in H is exactly

    F'(H) = −r² [ C'(H)+2/(3D) ].

Branch II of moment frontier (H>=1/30) has q_min'(H)>0, so C'<−1/(3K). Since D>2K, bracket negative; F strictly increasing on branch II. Thus disregard everything beyond H=1/30.

Branch I has rho∈(0,1/30) with q_min=1/4−rho+15rho² and H=(9/4)rho(1−10rho)². Hence with w=1−10rho and u=1−30rho,

    C'=4A/(9w)−1/(3K),
    C''=160A/(81w²*w*u).

Suppose bracket vanishes at an interior point. Then 4A/(9w)=r/(K D). Implicit differentiate r equation:

    r'=(psi−r C')/(C−H psi') <= r²/(D² C)

at that point, because psi−r C'=r²/D² and psi'<0. Also C''=(40/9)r/(K D w² u). Branch I uniform bound C>=1/3+1/(180K)>1/3 (from q_min<=1/4, H<=1/30, A>=0). Thus C''>2r'/D²: it suffices C>(9/20)*K*r*w²*u/D³, whose RHS <=(9/20)/(12K)<=3/32<1/3. The derivative of bracket C'+2/(3D) is therefore strictly POSITIVE at any zero. Every interior stationary point of minimized F is consequently a strict maximum (F' changes + to−), never a minimum. The global minimum on branch I is at H=0 or H=1/30. Together with branch II this is the desired all-parameter endpoint theorem, with strict exclusion of any other H minimizer.

H=0 gives previous 2+2+1 chart, V=3K/[20(20K+1)]. H=1/30 gives two-level centered null with multiplicities2,3; uncentering and scaling v preserves these equal groups. By exact scalar reverse-lift, when this endpoint is globally minimal E is a valid rank-two minor matrix with group-symmetric entries, because metric-dual constraints are symmetric under within-group permutations. G=pp^T−2E vanishes on 1 and v, so has zero cross group block (constant cross entry must vanish by group-sum constraints), each diagonal block scalar regular simplex. Thus actual geometry is the weighted orthogonal bipyramid of [pass163](https://github.com/eliottcassidy2000/math/commit/30ed222106d90052892c765321355a134cb7fcf7). Its scalar cubic solution is exact. Conversely that family is feasible for every K, so whenever endpoint1 is minimal its value equals the bipyramid optimum (lower from reduction, upper from actual minimizer). Comparing these two families is sufficient for the global minimum.

## Unique crossover between interior phases
Derivative V0'(K)=3/[8000(K+.05)^2]. For weighted bipyramid V23'(K)=(10/9)delta_*². Its f''>= (20/9)(K+.2), so |delta_*|<=9/[625(K+.2)]; hence V23'<=90/[390625(K+.2)^2]<V0'. At K=.4, V0=1/150 strictly lower than bipyramid (equality theorem); at infinity V0→3/400=.0075 while V23→9/1250=.0072. Thus difference strictly increasing and crosses exactly once. State crossing value above is numerical; exact definition by cubic and equality of values. Critical K=.4 continuum and larger B already established in pass167.

## Atlas roots
- [Convex support circulation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/convex-interval-tension-supporting-circulation.md): supporting function versus rough numerical optimization.
- [Beta moment fences](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-moment-exact-threshold-fences.md): actual exact sign at possible transition.
- [Interval amplification versus global joins](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/amplifying-width-versus-joining-successive-intervals.md): local minima versus global joining; here endpoint principle proved all the way.

This completes d5 unrestricted rank-two exterior Frobenius degree-two variance problem in unitary phase separation. It is a concrete comparison geometry theorem motivated by absolute shtuka, not a construction of global arithmetic shtukas or proof of open number-theoretic conjectures.
