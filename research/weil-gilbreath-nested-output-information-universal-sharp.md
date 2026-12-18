# Sharp universal nested output information loss by clipping entropy

Take the nested deadline suffix model: Q∈[a,b], U given Q uniform on [0,Q], L=log(b/a)>0. Keep the lossless initial cell below a. A nested interval scheme starts with [a,b] and splits one cell at each step. At n cells let A_n be its worst-prior same-prior information loss, before versus after reporting the cell of U. Then
     
    limsup_(n→∞) n A_n ≥ L/(e log 2).

For the matching upper bound use the [depth-dependent attaining scheme for the largest log-gap constant](https://github.com/eliottcassidy2000/math/blob/561fc8a8bf6d8470dbeba2824aa33d93668eabeb/research/gilbreath-nested-output-largest-gap-sharp-ratio.md): uniform reconstruction gives A_n≤W((exp(D_n)−1)/e), with D_n the largest log width, so limsup nA_n≤L/(e log 2) for that scheme. In contrast with [pricing that particular bank](https://github.com/eliottcassidy2000/math/blob/a7873677822c958d2e2bcc5bd57aa79c54ea4d9a/research/gilbreath-nested-bank-worst-prior-information-loss.md), the lower bound here is for every nested interval scheme, including adaptive choices based on previous bin widths. It is not an assertion about randomized encoders or schedules that remove existing cuts.

## A bounded number of exceptional widths

Normalize log widths to sum one. Suppose the finite limit superior of nA_n is c. By the [one-bin exact loss law](https://github.com/eliottcassidy2000/math/blob/2a1a3643eb71d0a2ece91352b45447d94b0b4fe5/research/gilbreath-output-compression-exact-single-bin-minimax.md), each log width is O(1/n). Fix any T>ec/L. There are only boundedly many bins with normalized width greater than T/n. Otherwise, along a subsequence attack all such bins by the [tapered subcollection prior](https://github.com/eliottcassidy2000/math/blob/a930aa0fefd0b79c78aa4850de818f6f5414cff3/research/weil-gilbreath-deadline-all-interval-quantizers-minimax.md). With m selected bins, its loss is at least W((exp(LT/n)−1)/e)−O(1/(nm)). If m is unbounded, this gives limsup nA_n≥LT/e>c. Thus both the number and the total width of the exceptions are controlled: their total width is O(1/n).

## Clipped entropy bounds the productive part of every split

For normalized widths x define
     
    H_h = Σ x log(1/min(x,h)),  h_n=T/n.

Holding h fixed, a split x→u+v increases H_h by at most h log 2, *even when x>h*. If x≤h, its exact increase is x times the binary entropy; it is at most h log 2. If x>h, each child above h contributes zero to the increase; a child z below h contributes z log(h/z)≤h/e. With two children below h and total x>h, concavity bounds their combined contribution by x log(2h/x), which decreases on [h,2h] and is at most h log 2. This is why clipping uses a line through the origin, not a tangent line at h.

Compare stages n and n+1 by first splitting at h_n, then lowering the threshold to h_(n+1). Only children or unchanged bins with width above h_(n+1) gain anything from lowering the threshold. On the new partition their total width is O(1/n), so this gain is at most O(1/n) log((n+1)/n)=O(1/n²). Therefore
     
    H_(h_n) ≤ T log 2 · log n + O(1).

On the other hand min(x,h_n)≤h_n for every x, giving H_(h_n)≥log n−log T exactly. Thus T log 2≥1. Let T decrease to ec/L. This proves the lower bound, including schedules with exceptional heavy cells that might otherwise defeat a largest-gap argument.

**Scope.** The result prices information loss under one fixed prior at a time, maximizing over priors for each stage. It does not require the maximizing prior to stay the same across stages, and makes no assertion about the real prime-gap process.
