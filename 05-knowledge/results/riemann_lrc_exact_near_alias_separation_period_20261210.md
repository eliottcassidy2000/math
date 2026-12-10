# Exact speed-one separation law for dyadic divisor near aliases

The [uniform-phase obstruction](riemann_lrc_speed_one_uniform_phase_near_aliases_20261210.md)
showed that the runners from two divisors of D+1 can look alike at
all but O(1/D) of the speed-one phases. The profile in that example
is actually periodic at the microscopic address scale. For the
two particular divisors 3 and 11, the exact fraction of real
phases separating the two candidates is
```
p_D = 160(D+1)/(33 D²),     D=2^s, s≡5 mod 10.
```
More generally any fixed admissible divisor pair r,t has a
finite-period formula below, without asymptotic remainder once
the clusters of endpoints are disjoint.

## 1. Exact atom locations with periodic offsets

Use M=2D² and L=2D as in the cited note, and let
`r≥3` be an odd divisor of D+1 with `m=(D+1)/r≥3`.
Define `h_r(k)` as the least positive-endpoint representative
in `{−r+2,−r+4,…,r}` of `r−(r+1)k mod 2r`. Equivalently,
`h_r(k)=r−(((r+1)k) mod 2r)`. This has period r, since r is odd.
Write `B_k=(L+2)k`. The full D narrow-band odd atoms are exactly
```
a_k=B_k+h_r(k),       0≤k<D.
```
In fact `j=(k+h_r(k))/r` is integral of parity `1−k`;
then a_k is odd and `mn a_k≡−mk+(D−1)j mod M`,
using `n(2D+1)≡−1` and `nmr≡D−1`. This signed
residue equals `((D−1)h_r(k)−2k)/r`. Since
`−r+2≤h_r(k)≤r` and `0≤k≤D−1), it lies in
`[−D+1,D−1]`. The addresses increase strictly, start at r,
and end at M−r; thus all D are distinct and exhaust the
narrow band by invertibility of mn modulo M.

At the two indices k=1 and k=D−2 the offsets are −1 and 3
respectively, regardless of r, since `D≡−1 mod r`.
These give the two excluded core cells at addresses L+1
and M−L−1. Removing them from both sets does not affect
any pair difference, even for gates with an endpoint there.

## 2. The local four-endpoint calculation and wrap terms

For divisors r,t put
```
f_k(w) = 1_(w≥h_r(k)) − 1_(w≥h_t(k)),
ell_k = measure{w∈R : f_(k+1)(w−2) − f_k(w) ≠ 0}.
```
Both sequences have common period H=lcm(r,t).
Each ell_k is computed by sorting the four endpoints
`h_r(k),h_t(k),2+h_r(k+1),2+h_t(k+1)`.

For an arc starting at x, crossing an atom at x=a removes
it and crossing x=a−L inserts it, modulo M. For the **difference**
of the two profiles, an exit of index k contributes
`−f_k(x−B_k)` and an entry of the same index contributes
`+f_k(x−B_k+L)`, in the corresponding bounded cluster.
This follows by taking the difference of two single-atom arc
indicators; any choice at the endpoints is immaterial to length.
The centers B_0,…,B_(D−2) have disjoint endpoint clusters
when, for instance, `D≥2 max(r,t)+10`.
For `1≤k≤D−3`, the exit of k and the entry of k+1
are the only contributions at B_k, giving length ell_k.

There are two wrap clusters. Put `d=|r−t|).
At B_0 the exit of D−1 wraps from `B_(D−1)=M−2`;
the entry of index 1 has zero difference. The two remaining
terms there are `−f_0(w)−f_(D−1)(w+2)`.
Their supports have lengths d each and are disjoint:
their endpoints come from the positive r,t and the
negative −r,−t. At B_(D−2) the exit of D−2 has zero
difference and the entry of 0 wraps; the two terms are
`f_(D−1)(w−2)+f_0(w−4)`. Their supports, with
endpoints `4−r,4−t` and `4+r,4+t`, are again
disjoint and each has length d. Thus these clusters count
4d in total. But `ell_0=ell_(D−2)=ell_(D−1)=ell_D=d`,
using `h_r(D)=h_t(D)=1` and the previously evaluated offsets.
Consequently the wrap contributions turn the sum into
exactly `Σ_(k=0)^D ell_k`. Since H divides D+1, the
full separating length, in unscaled address units, is
```
(D+1)/H · Σ_(k=0)^(H−1) ell_k.
```

For r=3,t=11 the period sum is 320, reproducing the direct
integer sweep at D=32 and D=32768. The exact fraction
follows by division by M. A minimal replay of the period is:

~~~js
const h = (r,k) => r - ((r+1)*k)%(2*r);
const f = (r,t,k,w) => +(w>=h(r,k)) - +(w>=h(t,k));
function ell(r,t,k) {
  const a=[h(r,k),h(t,k),2+h(r,k+1),2+h(t,k+1)].sort((x,y)=>x-y);
  let n=0;
  for(let i=0;i<3;i++){
    const w=(a[i]+a[i+1])/2;
    if(f(r,t,k+1,w-2)!==f(r,t,k,w)) n+=a[i+1]-a[i];
  }
  return n;
}
let S=0; for(let k=0;k<33;k++) S+=ell(3,11,k);
if(S!==320) throw Error("period mismatch");
~~~

## 3. Consequence for uniform sampling

With an equal prior on the known pair and q independently
uniform phases on the informative M-grid, the best possible
success probability is exactly `1−(1−p_D)^q/2`.
A disagreement identifies the candidate; in its absence
the observed phase/count transcript is identical under both.
Sampling until identification has mean `1/p_D∼(33/160)D`.
By contrast one placed phase already separates the pair.
This is a result for the divisor near aliases and continuous
uniform phase sampling, not the unrestricted speed-one
adaptive decoding problem.
