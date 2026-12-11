# Quantitative near-Poisson ambiguity counts from finite strip elimination

For fair iid inputs let \(A_w(r)\) be [Hadamard's ambiguity event](hadamard_rule30_shield_first_column_exact_ambiguity_20261211.md)
for the first output bit when only the unknown extreme right bit
is varied. Count it at \(n\) consecutive positions, with
\(\lambda=n2^{-w}\). Its distribution differs from
\(\operatorname{Poisson}(\lambda)\), in total variation, by at most
\[
 2\min(1,\lambda^{-1})\lambda\left[
      8w\,2^{-w}
       +2\sum_{s=2,4,\ldots,22}
                     (1-2^{-D_s})^{\lfloor(w-1)/D_s\rfloor}
       +2^{-10}\right],
\]
where \((D_2,D_4,\ldots,D_{22})
=(2,4,5,7,7,8,10,12,12,13,14)\).
The bound is intentionally finite: it yields a small uniform
error on the rare scale, not convergence in total variation
as \(w\) grows unless the finite-strip argument is extended.

First, for any even separation \(s<2w\),
\[
 \Pr(A_w(r+s)\mid A_w(r))\le 2^{-s/2}.
\]
Indeed the first \(s/2\) gate pivots of the displaced event
lie strictly to the right of \(r\), so are fresh; ordered
left-permutivity makes them independent fair tests conditional
on the old word. Odd separations are exactly independent by
Hadamard. Distances at least \(2w\) are disjoint in the input.

For the small even separations, use Hadamard's absorbing strip.
For any interior state \(x\), packed low bit first, the two
possible next words, including the outgoing boundary bit, are
\[
   ((x\ll2)\mathbin{\mathrm{XOR}}((x\ll1)\mathbin{\mathrm{OR}}x))
       \mathbin{\mathrm{XOR}}d,\quad d=0,1.
\]
If the boundary bit at position \(s-1\) is one the path dies.
Starting with all possible interior states, remove at each
round any state which has one driver choice giving death
or going to a state already removed. The small replay below
empties the retained set at the displayed \(D_s\).
Thus from every surviving state, at least one driver word of
length \(D_s\) causes death, and the independent fair driver
gives survival at most \((1-2^{-D_s})^{\lfloor(w-1)/D_s\rfloor}\).
This does not require a spectral estimate on the surviving
partial-branch components.

Now use [Arratia–Goldstein–Gordon's local-dependence bound](https://doi.org/10.1214/aop/1176991491)
with radius \(2w-1\). The disjoint-neighborhood conditional
term vanishes. The product-mean term and all odd lags together
are at most \(8w\lambda 2^{-w}\). The displayed strip bounds
handle the first eleven even separations in both directions.
The remaining even separations contribute at most
\(2\lambda\sum_{j\ge12}2^{-j}=2^{-10}\lambda\)
by the fresh-pivot bound. This is the claimed estimate.

~~~js
const expected=[2,4,5,7,7,8,10,12,12,13,14];
for(let s=2;s<=22;s+=2){
  const n=1<<(s-1),mask=n-1;
  let keep=new Uint8Array(n);keep.fill(1);
  let live=n,D=0;
  while(live){
    let step=new Uint8Array(n),k=0;
    for(let x=0;x<n;x++)if(keep[x]){
      const y=(x<<2)^((x<<1)|x);
      if(!(y&n)&&keep[y&mask]&&keep[(y^1)&mask]){
        step[x]=1;k++;
      }
    }
    if(k===live)throw Error("closed fully branching region");
    D++;live=k;keep=step;
  }
  if(D!==expected[s/2-1])throw Error("wrong emptying depth");
}
~~~
