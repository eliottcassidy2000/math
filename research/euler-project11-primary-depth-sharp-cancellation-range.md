# The full cancellation range in a uniform-slope primary link

Take the [uniform-slope reciprocal family](https://github.com/eliottcassidy2000/math/blob/032a028941be72234437854725bf4fb9bb1e54b5/research/project11-primary-depth-reversed-link-reciprocal.md), H(t)=V(p^e t), with V of degree r, constant 1 and unit last coefficient. Put N=floor((d−1)/e). The gap between the valuation-envelope cutoff r+N and the actual cutoff is at most r−1. That bound is sharp over arbitrarily high precisions with *every intermediate gap* on a single link: take V(t)=1−t^r. The reciprocal has support exactly at multiples of r, so

    q* = r+r floor(N/r),    (r+N)−q* = N mod r.

The relevant valuation envelope here is the uniform-slope upper bound r+N, not the tighter integer packing using just the nonzero coefficients: for the sparse V above that tighter packing already gives equality.

There is also a family with **every coefficient nonzero and the same valuation profile** that attains the maximal deficit by actual cancellation at every prime. Take V(t)=1+t+⋯+t^r; its reciprocal is (1−t)/(1−t^(r+1)). Its support is exactly the classes 0 and 1 modulo r+1, and coefficients there are ±1, even at p=2. Since all the coefficients of H have valuations e,2e,…,re and the coefficient of t alone allows every degree up to N in the valuation packing, the packing bound is r+N. The actual deficit is zero at N≡0,1 mod r+1, and otherwise is N mod (r+1)−1. Thus every gap from 0 through r−1 is attained periodically *without a missing coefficient*.

For example at r=3 this dense family reads degree residues 0,1 modulo 4, and the packing errors cycle 0,0,1,2. Holding the slope and the link fixed, increasing precision can expose whole runs of already known zero reciprocal coefficients before the next nonzero term. This is a sharper warning than a single cancellation at a single precision: the exact stopping depth has intrinsic residue phases even though the coefficient valuation profile does not change. It is an ordinary primary-link calculation, not higher Witt gluing.
