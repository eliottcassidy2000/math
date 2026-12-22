# All distances in the cyclic single-high binary observer

Let K named candidate slots wrap around a circle, and allow one physical reading for every unordered pair of distinct cyclic boundary marks: the intervening nonwrapping interval or its known-total complement (count one, not both). Let 2r>0 of the K boundary marks separate unlike labels. Then at target distance 1<=d<=K−1 the exact minimum fixed bank is

    r d + r max(0,d−(2r−1)).

No bank works at d>=K. This extends [Hadamard's law up to distance 2r−1](https://github.com/eliottcassidy2000/math/blob/54c4224c2df019fd19c5a0ca881dd59b397b7589/research/hadamard-gilbreath-coarse-binary-single-high-run-frontier.md). In particular its scope is the simple cyclic-boundary query model; it does not count two complementary physical intervals as separate reports. If such copies are available, it is a valid construction but the matching high-distance lower bound may change.

Proof. An interval distinguishes two opposite-color candidate slots iff its two endpoint boundary marks lie on different sides of the circular arc between the slots. Consecutive opposite-color slots force degree d at every transition mark. At most binom(2r,2) queried edges can count twice toward these degrees. Together with the ordinary incidence bound this gives cost at least max(rd,2rd−binom(2r,2)). Each transition mark has only K−1 distinct incident edges, giving impossibility beyond this. For d<=2r−1 use the existing cycle construction.

For d>2r−1 put a=d−(2r−1). Take the full clique on all 2r transition marks and connect each of any a neutral boundary marks to every transition mark. For an arc between opposite-color slots, let j be the number of transition marks in the arc, so 1<=j<=2r−1. The clique contributes j(2r−j)>=2r−1, and each selected neutral mark adds at least min(j,2r−j)>=1 regardless of its side. Thus every relevant cut has distance at least d, and the cost binom(2r,2)+2ra achieves the lower bound. In particular one need not use any neutral-to-neutral reads. At highest distance the optimum includes every edge incident to a transition mark and no others.

For the trusted-total Lucas pulse at L=2^k−1, there are K=L candidates and 2r=K−1 transition marks. The earlier law is short by exactly one feasible level: d=K−1 requires (K−1)^2/2+(K−1)/2=K(K−1)/2, the entire simple boundary bank. This is an exact latent read-model theorem, not a consecutive-prime realization.
