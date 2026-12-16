# A real-root gate shrinks the four-prime inverse to 526 candidates

In the [no-cap four-prime inverse](https://github.com/eliottcassidy2000/math/blob/81a7d02c4199243857360ff0ea191b88d83a6c4a/research/gilbreath-clean-wheel-no-cap-inverse-two-moment-four-primes.md), the 43,264 possible first two shifted prime counts can be screened without extracting a square root or testing integer factorability. Only **526** survive the ordered real-root relaxation below, and their second count never exceeds **1890**. The original largest first-pair trial count was 99,845. This is a prefilter, not a replacement for the exact integer and prime tests.

After choosing the first two counts a<b, let V1,V2 be the remaining pair's one- and two-site survivals. Put q_i=1−1/a_i in increasing order for the two unknown counts. Their product is V1 and their sum is σ=(4V1+1−V2)/2. Therefore they are roots of f(t)=t²−σt+V1. To relax the remaining arithmetic but retain the order and spacing information already implied by the even eligible counts, demand only a_3≥b+2 and a_4≥b+4 independently. Let L=max(V1,1−1/(b+2)) and R=1−1/(b+4). The exact closed real-root feasibility for that relaxation, allowing an infinite count at q_4=1, is:

* V1>0, σ>0, and σ²≥4V1.
* L≤σ/2 and f(L)≥0, forcing q_3≥L.
* R≤σ/2 or f(R)≤0, forcing q_4≥R.

The term V1 in L is exactly the condition q_4≤1, since q_3q_4=V1. Strict finite counts and a_4≥a_3+2 are deferred to the exact inverse. A preliminary product bound V1≥(1−1/(b+2))(1−1/(b+4)) is redundant but cheap.

## Replay patch

In the linked inverse, after computing d1,d2,n1,n2 inside the first-pair loop, insert these lines. Initialize counters before the loop and check [32128,8320,526,1890] afterward. The original integral and two-bank checks remain unchanged.

```js
let [productGate,realGate,orderedGate,maxOrdered]=[0,0,0,0]; // before the loop
```

```js
const v=b+2n,w=b+4n
if(n1*v*w<d1*(v-1n)*(w-1n)||n1>=d1)continue
productGate++
const sig=4n*n1*d2+d1*d2-n2*d1, dn=2n*d1*d2
if(sig<0n||sig*sig*d1<4n*n1*dn*dn)continue
realGate++
const [l,L]=n1*v>=d1*(v-1n)?[n1,d1]:[v-1n,v]
if(2n*l*dn>sig*L||l*l*dn*d1-sig*l*L*d1+n1*L*L*dn<0n)continue
const t=w-1n
if(2n*t*dn>sig*w&&t*t*dn*d1-sig*t*w*d1+n1*w*w*dn>0n)continue
orderedGate++
maxOrdered=Math.max(maxOrdered,j)
```

This keeps the addresses of the first two prime counts separate from the real-root geometry of the remaining pair. It is an inverse test for CRT hazard banks and does not address endpoint primality.
