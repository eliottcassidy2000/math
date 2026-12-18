# Phase-gated excursions improve the all-length Collatz high-site quota

**Proved:** In any sufficiently long hypothetical nontrivial positive
Collatz cycle, at least **1.67%** of its odd sites lie at or above twice
its minimum. This does not use a finite period list, and does not
exclude any period. It improves the
[1.46% Catalan first-low argument](https://github.com/eliottcassidy2000/math/blob/0ed226dc89ada6da292d7e0cd09dc7c1be818021/research/riemann-collatz-long-cycle-positive-density-outside-minimum-band.md)
by restricting where a completed high run can start.

## One terminal phase gates every ascent in a window

Set beta=log2(3), alpha=beta−1. Write k for cycle odd length,
m for its minimum, s for the number of odd sites at least 2m.
Band b is [2^b m,2^(b+1)m). All forward transitions rise at most
one band since T(x)<2x for x>1.

For a segment of t=O(log k) steps in a cycle with m>=k,
the [one-sided threshold proof](https://github.com/eliottcassidy2000/math/blob/901c38558d49132d1f6a55f6e5bc182192475498/research/collatz-marked-bands-six-billion-step-farey-horizon.md)
works for all large k, not only the previously certified fixed horizon.
Indeed, write the suffix correction as
E_j=sum log2(1+1/(3x)) over j sites. For j>i the correction
E_j−E_i is O((j−i)/m), but the gap that could be crossed is
ceil((j−i) beta)−(j−i) beta, at least a fixed positive multiple
of (j−i)^(-13.3) by the two-logarithm estimate of Rhin
([application and original reference in Simons–de Weger, Lemma 12](https://math.deweger.net/papers/%5B35a%5DSidW-3n%2B1-v1.44%5B2010%5D.pdf#page=10)).
The same bound keeps the thresholds below 1. Since
(log k)^(14.3)/k -> 0, the entire flag order persists.
An actual band/halving itinerary therefore belongs to one of the
t+1 ideal terminal phase cells.

In each such cell the suffix increments d_j are 1 or 2, with at most
alpha*t+1 instances of 2. For a step from band b to band c the
physical exponent is d_j+b−c. Thus if b=0 and c=1, positivity
forces d_j=2. A high run starting from the low band can begin only
at one of those positions. This is the same retained band label as
in the [two-state chart transfer](https://github.com/eliottcassidy2000/math/blob/b49bbbbab7819d4ce4f521933b54032747290cfd/research/collatz-two-band-phase-transfer-sharp-chart-growth.md),
here applied to runs reaching arbitrary bands.

## Upper bound by independently pricing only eligible starts

Let C(z)=sum_(j>=0) Cat_j z^j and z=1/38. For a complete high run
of length j, the allowed shapes are bounded by Cat_j, as in the
original proof (ignore any phase restrictions after the first rise).
For each possible start independently choose nothing or a complete
run, even allowing the choices to overlap. This upper-bounds their
total weighted count by C(z)^(alpha*t+1), weighting each high site
by z. Any last open run of length j fixes its own starting time,
contributes at most Cat_j options, and costs terminal weight <=2^j.
Summing over that run multiplies the upper bound by at most C(2z).
Hence the total terminal weight of words with <=d high sites and a
low start is at most
`(t+1) C(2z) C(z)^(alpha*t+1) z^(-d)`.
The count without terminal weights is smaller. If m<k, do not use
the phase gate at all: the same bound holds replacing alpha by 1,
by using every possible start position.

For each fixed band word starting low, the exact finite one-cut
compiler gives at most 4(t+1)/3 + 2^b*m/3^(t+1) terminals in final
band b with eligible starts. The cuts of the normalized real maps
compose with at most one new cut per step, each image piece has
integer terminal spacing 2*3^t, and the start condition removes
every third position. See the proof linked above for that bound.

As in the first-low proof, among the k cyclic windows with r+1
sites, at most (r+1)s/(d+1) have more than d high sites. Trim each
other window past its j leading highs. Its remaining length is
t=r−j and it may have at most d−j highs. Its terminal determines
the original window along the cycle because the cycle acts as a
permutation. Summing the bounds on the trimmed windows gives

    k <= (r+1)s/(d+1)
         + O((r+1)^2 exp(eta*r) (1 + m/3^r)),

where d=floor(e*r), e=0.016705, and eta=alpha*log C(z)−e*log z.
Both geometric trim ratios z/C(z)^alpha and 3z/C(z)^alpha are <1.
For m<k replace alpha by 1 in eta and in those ratios.

## Parameters

Rhin and the whole-cycle log identity give
0 < H log 2−k log 3 < k/(3m) and m=O(k^14.3).
Choose A with 13.3/(log 3−eta)<A<1/eta, possible because
eta<log(3)/14.3 (exact check below). Put r=ceil(A log k).
After division by k both errors vanish polynomially, even with
the prefactor (r+1)^2. The phase order holds throughout these
windows whenever m>=k. For m<k instead put r=ceil(log k).
Here eta with alpha=1 is less than 1 and less than log 3, so both
errors still vanish. Therefore s/k>=0.016705−o(1), which gives
the claimed 1.67% for all sufficiently large k.

Optimizing z in this specific estimate gives about 1.6711%;
the larger remaining gain would require imposing the later
rises and actual overlap restrictions *inside* the high runs,
not just the first rise.

### Exact numerical certificate

The atanh expansion bounds each logarithm with downward-rounded
terms plus one unit per term and a geometric tail bound.

```js
const S=10n**36n,N=300n;
function logs(a,b){const p=a-b,q=a+b;let v=0n;for(let j=0n;j<N;j++){const d=2n*j+1n;v+=2n*S*p**d/(d*q**d);}const d=2n*N+1n;
 const num=2n*S*p**d,den=d*q**(d-2n)*(q*q-p*p);return [v,v+N+(num+den-1n)/den];}
const [L2,U2]=logs(2n,1n), [L3,U3]=logs(3n,1n), [,U38]=logs(38n,1n), [,UC]=logs(5139n,5000n);
if(1000n*U3>=1585n*L2)throw Error("alpha");
if(5139n**2n+38n*5000n**2n>=38n*5000n*5139n)throw Error("Catalan upper");
if(143n*(58500n*UC+16705n*U38)>=10000000n*L3)throw Error("margin");

```
