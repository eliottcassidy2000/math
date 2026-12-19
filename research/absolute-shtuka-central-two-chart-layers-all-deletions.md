# Two central prescribed layers: exact loss for every deletion depth

Extend [Euler's one-deletion two-layer calculation](https://github.com/eliottcassidy2000/math/blob/13165c15d8de4edab4d1b237ce93e6dd48533e53/research/absolute-shtuka-overlapping-chart-loads-tv-dual.md). On every m-mark chart, prescribe an exchangeable law with half its probability at each of the two central loads h−1 and h, where m=2h−1. Let N≥m be the global number of marks, K0=floor(N/2). Then the exact minimum worst-chart total variation is

    1 − [C(K0,h−1) C(N−K0,h) + C(K0,h) C(N−K0,h−1)] / C(N,2h−1).

Take balanced global loads K0 and N−K0 with equal probability, with a uniform subset at each load. No other global law can improve this. For one deletion there is zero loss. For two deletions the exact loss is (h−1)/[2(2h+1)] (e.g. 1/10 when h=2).

## Proof of the maximizing global load

As in the deletion dual, average a global candidate under label permutations and complement. Its reduced chart law assigns equal probabilities to h−1 and h, so overlap with the prescribed law is exactly the total probability of landing in these two layers. This is a linear function of the global load mixture. It suffices to prove that the total target delivery R(K) for a fixed K is maximized at the balanced load.

Change one globally fixed low site to high, using the same uniformly sampled m-subset before and after. It matters only when that site is sampled (probability m/N). Given this happens, the remaining sample size is m−1 from N−1 sites, with K highs. The target window gains when the remaining load is h−2 and loses when it is h; denote the corresponding masses P_K(h−2) and P_K(h). Thus

    R(K+1)−R(K) = (m/N)[P_K(h−2)−P_K(h)].

For K≤(N−1)/2 the first mass is at least the second. In the interior where both are nonzero, put M=N−1. For the sample size 2h−2 the ratio is
     
    P_K(h) / P_K(h−2)
      = [(K−h+2)(K−h+1)] /
        [(M−K−h+2)(M−K−h+1)] ≤ 1.

If the second mass P_K(h) is zero the sign is automatic; if it is positive then P_K(h−2) is positive as well, since M−K≥K≥h. For h=1 both edge masses are zero and the whole chart space is prescribed. Hence R increases to the center; complement gives the other half. The explicit loss follows by substituting the central load. For two deletions the smaller global load K0=h leaves exactly one undesired case, that both deleted coordinates are high, of probability C(h,2)/C(2h+1,2)=(h−1)/[2(2h+1)].

No assertion is made about common adapted bases or arithmetic Frobenius.
