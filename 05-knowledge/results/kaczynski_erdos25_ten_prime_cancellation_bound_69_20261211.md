# The ten-prime sparse cancellation gap narrows to [62,69]

2026-12-11. [Shannon's prime gate](shannon_erdos25_steiner_prime_gate_and_defect_tax_20261211.md) drops the formal ten-prime Steiner ceiling of 84 to 79. At most 42 omission facets of size at most five yield the stronger signed bounds

    E <= 69,qquad -E <= 63.

An explicit 42-block certificate below realizes E=62. These are pointwise conductor-correction bounds; no full Erdős #25 or prefix assertion follows.

## Positive sign: missing triples cost more than their own count

Let t be the number of five-blocks, s=42-t, U the number of missed four-sets in their shadow, and R the repeated incidences in that shadow, counted with multiplicity. Then U-R=210-5t=5s. Write u,c for the missing four- and three-sets in the full complex, after smaller facets are added. In particular u>=U-s.

For every triple, there are seven containing four-sets. The total face incidences there from five-blocks is even (each five-block containing the triple contributes two). Hence the sum of missing and repeated incidences at that triple is odd and at least one. If the triple is absent from the full complex, all seven incidents are missing and none repeats. Summing this extra charge gives

    4(U+R) >= 120+6c,    hence    u >= 15+(3/2)s+(3/4)c.

Also all four-sets containing a missed triple are absent. Complementing changes this upper shadow into the lower shadow of c seven-sets, so u>=KK(c,7), the usual exact [Kruskal–Katona shadow](https://real.mtak.hu/115975/1/P01.pdf). The vertex-edge part satisfies 1-v+e<=1-10+45=36. Thus

    E <= 84+c+s - max(ceil(15+(3/2)s+(3/4)c), KK(c,7)) <=69,

by the finite integer bound below.

## Negative sign: pay the triangle shadow of the five-blocks

Let q be the number of distinct four-faces from the t five-blocks, and b the number of additional maximal four-faces. Then q>=KK(t,5), and the full number of four-faces is q+b. Let f be the full number of triples. Two separate budgets give

    f <= 42+3b+9t,      f <= 42-t+3b+2q.

The second holds because any triple inside a five-block belongs to at least two distinct four-faces from that block, so the triangle shadow of those blocks has at most 2q triples. The remaining maximal four- and smaller facets cost at most 4b and 42-t-b triples. Since 3f<=8e, the opposite sign is bounded by

    -E <= 9 + (5/8) min(120,42+3b+9t,42-t+3b+2q) - q - b + t.

Over 0<=t<=42, 0<=b<=42-t and KK(t,5)<=q<=min(210,5t), the integer numerator at denominator 8 is at most 507. Hence -E<=63.

## Tiny replay and explicit lower certificate

```js
const C=(n,k)=>{if(n<k||k<0)return 0;let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return Math.round(r);};
function KK(t,k){let a=0,n=10;while(t){while(C(n,k)>t)n--;a+=C(n,k-1);t-=C(n,k);n--;k--;}return a;}
let plus=-Infinity,minus=-Infinity;
for(let s=0;s<=42;s++)for(let c=0;c<=120;c++)
 plus=Math.max(plus,84+c+s-Math.max(Math.ceil((60+6*s+3*c)/4),KK(c,7)));
for(let t=0;t<=42;t++)for(let b=0;b<=42-t;b++)for(let q=KK(t,5);q<=Math.min(210,5*t);q++)
 minus=Math.max(minus,72+5*Math.min(120,42+3*b+9*t,42-t+3*b+2*q)-8*(q+b-t));
if(plus!==69||minus!==507)throw Error("upper certificate");
const blocks=[182,428,279,331,527,122,849,696,872,109,206,157,628,103,709,468,87,838,565,744,482,457,818,241,391,722,601,357,171,678,313,781,916,611,348,302,929,410,906,542,659,433];
const pc=x=>x?1+pc(x&(x-1)):0,d=new Set([0]);
for(let b of blocks){if(pc(b)!==5)throw Error("block size");for(let a=b;a;a=(a-1)&b)d.add(a);}
const f=Array(6).fill(0);for(let x of d)f[pc(x)]++;
if(String(f)!=="1,10,45,120,188,42")throw Error("lower certificate");
```

The lower certificate uses 10-bit masks for subsets of the core; its alternating sum is 62. It was found by local search, but its verification is finite and exact.
