# Two different obstructions on a Neményi pentagon

Continue the [native quartet pentagons](https://github.com/eliottcassidy2000/math/blob/0a4cce3926a345f2fa176507ebb5610d5fade7d0/05-knowledge/results/four_vertex_pentagon_quartet_atlas_20261206/NEMENYI-COHERENCE.md) and the [marked Mac Lane comparison](https://github.com/eliottcassidy2000/math/blob/59c1381527ac1a07041fa374b896c88f038ee2f0/05-knowledge/results/mac_lane_tournament_comparisons_20261208/README.md). The historical source is [Neményi's 1933 paper](https://doi.org/10.1002/zamm.19330130506); [Sáenz's five-constant theorem](https://link.springer.com/article/10.1007/s00707-008-0118-3) has broader hypotheses and a published erratum. Here we use only the self-contained body-force-free local model in the [stress atlas](https://github.com/eliottcassidy2000/math/blob/0a4cce3926a345f2fa176507ebb5610d5fade7d0/05-knowledge/results/five_stress_connection_atlas_20261112/STRESS.md). Fix one regular conformal coordinate Z on a simply connected chart, with no prescribed tractions. The deviator at z_i is (Z'(z_i))² times a real amplitude
```
lambda(z_i)=A |z_i|²+b Re(z_i)+d Im(z_i)+C.
```
Pressure has a fifth additive constant and is not observed here. Nonzero sample amplitudes are required, but isotropic points between sites may occur.

## 1. Five agreeing quartet signs need not glue; five is the exact test size

Write v_i=(1,Re z_i,Im z_i,|z_i|²). For prescribed sample signs s_i, a strict solution exists iff zero is not in the convex hull of the vectors s_i v_i: this is strict linear separation in R⁴. If zero is in the hull, Carathéodory gives a certificate on at most five vectors (eliminate weights by an affine dependence until at most five remain). Thus *any* finite sign read can be checked on at most five sites at a time. At five sites with all four-row minors nonzero there is one circuit w with Σw_i v_i=0. Its strict sign pair ±sgn(w) is the only missing pair. Indeed an orthant intersects the hyperplane w·lambda=0 exactly when the products w_i s_i contain both signs. All four-site restrictions are feasible by interpolation.

For the comparator at nonparallel sample directions, first test that relative edge flips have product +1 on every triangle. This is exactly the cut condition: declare one base vertex positive and recover each other vertex label from its edge to that vertex. Then apply the five-site test to the reconstructed signs. This gives a finite recognition rule for stress-induced switches on any fixed set of sites with no tied comparisons. It preserves labels; it is not a classification of unlabelled tournaments.

**Exact fixture.** Take Z=z²/2 and z_t=t+i t², t=1,…,5. The direction arguments 2 arctan(t) grow strictly in (0,π), so no comparisons tie. For the equivalent features (1,t,t²,t⁴) the primitive circuit is
```
w=(7,−26,36,−22,5).
```
The unsigned minors obtained by omitting each row in order are 168,624,864,528,120. The alternating word is locally feasible on every quartet but impossible on the five together. This extends the [parabola sampling observation](https://github.com/eliottcassidy2000/math/blob/0a4cce3926a345f2fa176507ebb5610d5fade7d0/05-knowledge/results/five_stress_connection_atlas_20261112/SAMPLING.md) from its one ordered curve to a sharp arbitrary-site cut criterion.

## 2. An exact two-test rule for five quartet charts with proportional overlaps

Label a chart Q_i by the site i that it omits. Put the five quartet charts on a pentagon. Each chart reports its nonzero sample amplitudes up to positive rescaling. Suppose the charts match proportionally on their three common sites along each pentagon edge. For any fixed representatives put r_i=lambda_(i+1,j)/lambda_(i,j) for a shared site j, with indices cyclic; the assumption makes this independent of j.

1. **Pentagon test:** the five sampled vectors can be rescaled into one common five-site vector iff Π r_i=1. Necessity follows by canceling the rescalings around the loop. For sufficiency set chart scales successively by the inverse ratios. Each site is present in four successive charts, a connected path, so the scaled sample value agrees wherever it appears.
2. **Stress test:** after that rescaling, the common sample vector belongs to a single Neményi field iff the one remaining scalar w·lambda vanishes. On a simply connected chart this fixes the four amplitude parameters; the common pressure constant can be supplied separately.

These are independent. Any positive pentagon holonomy can be realized with **positive amplitudes on all charts**: prescribe arbitrary positive edge ratios, and for each site propagate an arbitrary starting amplitude along the four-chart path containing that site. Each edge thus has the prescribed ratio on its common sites; each chart has four unconstrained real samples and hence its own interpolating field. Conversely on the fixture use lambda=sgn(w) and restrict it to each quartet. Every edge ratio is 1, so the marked sample transport closes, but w·lambda=96. No common field exists.

**One diagonal read detects all ratio holonomy.** Take any nonadjacent pair of charts. One path between them contains three charts and the other four. Of the three endpoint overlap sites, exactly two persist through the short path and the third persists through the long path. The two composite ratios are read directly at those sites; their equality is precisely Π r_i=1 (with the inverse used when traversing a backwards edge). So comparing one shared site from each path is sufficient; even knowledge of all relative signs is not. This gives a literal two-route pentagon check, although these five charts are not the five parenthesizations of one tensor product.

In Mac Lane's setting the marked comparison maps really are reassociations and the pentagon must close. Here a measured pentagon can fail in two separate places: the chart scales may come back changed, or the scales may close and the resulting samples fail the field's linear circuit. Keeping both checks is the extension; neither an unsigned count nor an actual Mac Lane pentagon can stand in for the field equation. There is no new claim about global displacement on multiply connected domains or the Chan–Pak spectrum.
