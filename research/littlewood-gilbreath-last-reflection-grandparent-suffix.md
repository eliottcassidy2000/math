# A Gilbreath reset that lasts two ticks jumps to the grandparent cap

In the [suffix cap ledger](./gauss-gilbreath-suffix-charge-overlapping-height-ledger.md), a reflection off a taller predecessor uses that predecessor's current cap as a restart height. Keeping the fact that the predecessor also evolves by absolute difference gives a sharper reset after one more tick.

Write x,y,z for three consecutive columns, so x'=|x−y| and y'=|y−z|, and let A(r),G(r) be deterministic caps for y(r),z(r) respectively. Let p(r)=y(r) mod 2 and Q(a,b)=Σ_{a≤r<b}p(r). Suppose x(s)≤B. Then for t>s,
```
x(t) ≤ max( B−Q(s,t), A(t−1),
            max_{s≤r≤t−2} [ G(r)−Q(r+2,t) ] ).
```
Each maximum is simultaneous over permitted input completions, and each suffix charge may be replaced by its separate minimum over the exact Pascal window. When A is already permanently at most h, a bound x≤h at any later tick is permanent. The grandparent term cannot be replaced by a local parity guess over odd primes.

## Proof by the last reflection

Call tick r a reflection when x(r)<y(r). If there is no reflection from s through t−1, each tick subtracts at least p(r), giving the first term. If the last reflection is at t−1, then x(t)≤y(t−1)≤A(t−1). Otherwise the last reflection occurs at r≤t−2. Since tick r+1 is not a reflection, the exact next height there is
```
x(r+2)= y(r)−x(r)−|y(r)−z(r)| ≤ z(r).
```
Now subtract at least the parity charge on every later tick. This gives the third term. On any plateau of the grandparent cap G, only its last r can be the worst subtraction, as with the ordinary suffix ledger.

This differs from [rounding a single reset using its parity](./hadamard-gilbreath-parity-rounded-suffix-plateau-ledger.md): it remembers the common predecessor magnitude across two successive ticks. It can be intersected with the previous one-column bound; neither is asserted to dominate the other on every input, because the two-tick term gives up one charge tick and the final reflection is handled separately.

## Strict local example

At tick 0 let x(0)≤2, y(0)≤2, z(0)≤1. Suppose y is even on ticks 0 and 1, and its certified cap at tick 1 is 1, so y(1)=0. The one-column parity-rounded ledger allows the first reset to set x(1)=2, followed by subtraction of 0, leaving bound 2. But y(1)=|y(0)−z(0)|=0 forces y(0)=z(0)≤1, and in fact the first reflection off a positive even y is impossible. More generally the two-tick formula bounds the *reflection branch* by 1, while the no-reflection branch still admits 2 in this example. To produce a strict bound on the whole trajectory, take caps B=2, A(0)=3,A(1)=1,G(0)=1 and known parity p=(1,1). Then the two-tick ledger certifies 1: initial term 0, last-reset term 1, grandparent term 1. The one-column parity-rounded ledger retains the impossible reset term 3−1=2 at r=0. There are compatible trajectories, for example y(0)=1,z(0)=0,y(1)=1. This is an exact finite improvement of the bound, not yet a wider prime-anchor certificate.