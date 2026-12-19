# A sharp cube-root loss for a hard cut under quadratic transport

The [even-shoulder stability argument](https://github.com/eliottcassidy2000/math/blob/0d6dffd1c86eaa560f2bc7628ec5201f77f5b87f/research/gauss-filtration-even-shoulder-quantitative-stability.md) controls the change of a hard cut by quadratic transport. The following exact bound isolates what that step can prove without more structure.

Let U,V have uniform marginals on [0,1] with arbitrary coupling, and let t∈[0,1]. If E[(U−V)²]≤D, then the greatest possible probability that the two threshold bits 1_{U<t},1_{V<t} disagree is

    2 min(t,1−t,(D/2)^(1/3)).

The two directions of crossing have the same mass a because the marginals assign identical mass to [0,t). On the crossing U<t≤V the U and V submeasures each have mass a and density at most one. Their total distance from t is minimized by filling [t−a,t] and [t,t+a], respectively. Thus the integral of V−U on that event is at least a², and Cauchy–Schwarz gives integral of (V−U)² at least a³. The reverse crossing has the same lower bound. Conversely interchange exactly the adjacent intervals [t−a,t) and [t,t+a) by translations of magnitude a, leaving the other points fixed. Both marginals stay uniform, the crossing mass is 2a and the quadratic cost is exactly 2a³. This attains every allowed a.

In particular, even equality of the marginal laws is not by itself enough to replace the cube-root hard-cut estimate with a better exponent. This is an exact **one-dimensional observer** obstruction, not a lower bound for the exponent of the even-dimensional modular extremizer problem. Improving the latter can still be possible if the proper-rank constraints rule out this form of interval exchange.
