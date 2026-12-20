# Minimum fixed bank at maximum moving-mark fault tolerance

The [four-gap deadline selector](https://github.com/eliottcassidy2000/math/blob/2bbb750fc4499e5d05d1235b68270f3a98dfc993/research/gilbreath-million-selector-adaptive-mixed-faults.md) moves one +2 mark. Generalize to n marked positions in order, each with an outcome label; assume the first and last labels differ. Let k be the number of boundaries where consecutive labels differ. With distinct physical interval queries, the **minimum fixed bank with cross-outcome distance n** has size

    k(n+1) − k(k+1)/2 + max(0,n−2k).

Cross-outcome distance n is exactly the largest possible, and it tolerates any combination of L wrong answers and E announced erasures with 2L+E≤n−1.

## Construction and lower bound

Number the boundaries 0,…,n and identify each interval query with its boundary edge in K_(n+1). For marks i<j, separating queries cross the cut I={i+1,…,j} (mark positions are numbered 0,…,n−1). In particular a differing adjacent pair forces **every edge** of the star at its boundary. The union of the k forced stars has k(n+1)−k(k+1)/2 edges. The first and last labels differ, so the cut consisting of all n−1 internal boundaries also needs n edges. The forced stars give just 2k edges across that cut, hence the additional lower bound.

Take all forced stars. Add M=max(0,n−2k) edges joining different nontransition internal boundaries to boundary 0, at most one per nontransition boundary. There are enough such boundaries since k≥1. To prove distance, any differently labeled pair has a cut I containing at least one transition boundary. Let a,b be the numbers of transition boundaries inside and outside I, and let u,w be the inside and outside counts of nontransition *internal* boundaries. If a,b≥1, forced stars alone contribute a(b+2+w)+bu. Since n=1+a+b+u+w, the difference from n equals (a−1)(b+1)+u(b−1)+w(a−1), which is nonnegative. If b=0 then a=k, and at most w of the M added edges are lost outside I. The total is at least 2k+M+(k−1)w≥n. This proves the matching upper bound. The endpoint-label hypothesis is used for the lower bound, not construction.

For the actual n=4 late selector the labels are (143,146,early,early): k=2 and the two forced stars have exactly seven edges. The general theorem explains the unique size-seven bank at distance four from the earlier exhaustive replay. A synthetic selector with a single change of label needs exactly 2n−2 edges, and one with all adjacent labels distinct needs every useful interval. This is a statement about single-moving-mark measurement geometry, not about whether future Gilbreath wheel paths have that form.
