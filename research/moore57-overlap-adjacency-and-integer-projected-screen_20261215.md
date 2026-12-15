# Weighted overlap adjacency and integer projection at 51 Moore moves

**PROVED conditional screen, not a construction.** The [51-move overlap screen](https://github.com/eliottcassidy2000/math/blob/6c8ce42d2127b4657c0946c4255f07911281e6bf/research/moore-57-ferrers-48-to-56-pin-bound.md#follow-up-5156-with-an-all-moved-requirement-at-51) leaves only 51 movers. The [two-indicator spectral screen](https://github.com/eliottcassidy2000/abstract-structures/blob/de1e669c7d8b67b17b485d521d0a7b0de6f15489/abstract-concepts/moore57-two-set-spectrum-and-51-pin-overlap-profile.md) then leaves 673–777 surviving sites and maximum overlap 6–12. Keep the overlap blocks as a *third named vector*, and round the remaining spectral projection on the actual marked coordinates, as in the [integer-neighbor-count observation bound](https://github.com/eliottcassidy2000/math/blob/8fb6ba04de7ff586eb6851ddcff15303cd5c926e/research/moore-observation-integral-spectrum-and-pentagon-wall_20261215.md). The upper end drops to **775**; there are 467 surviving (order, maximum-overlap) pairs in this exact necessary screen.

## The missing marked quadratic form

Let x mark the 51 movers and y the v surviving sites. Put c=Ax (number of movers adjacent to each vertex), w=(c−1)_+ and D=sum w=v−292. The design on mover pairs gives w·c=2550 and ||w||²=2550−D. Let a=yᵀAy be the total internal degree of the survivors. The pointwise overlap identities are very simple:
- For a surviving vertex i its degree in the remainder is 6+(Aw)_i. Each mover forbids one neighbor; an overlapped neighbor returns its duplicate charges.
- The same formula counts surviving neighbors at each w-positive vertex i. For a mover adjacent to i the removed neighbor is the mover itself; a different mover's star removes its unique common neighbor with i. Any duplicate is again counted by w. No triangle allows a neighboring mover to remove a second neighbor of i.

Thus yᵀAw=a−6v, and
```
a ≥ 6v + 6D + wᵀAw.
```
The last term is twice the edge sum of products of the two positive overlap weights. Adjacent repeat blocks are disjoint as sets of movers, but disjointness does not mean their physical overlap vertices have no edges. This is information neither the block-size totals nor the pair partition alone sees.

For any two of x,y,w form their inner products under A+8I−J/50, a PSD operator equal to 15 times the projection to the +7 eigenspace. Scale the Gram matrix by 50. In the order x,y,w it has entries
```
G_xx = 17799
G_xy = −51v                            G_xw = 127500−51D
G_yy = 50(a+8v)−v²                    G_yw = 50(a−6v)−vD
G_ww ≤ 50(a−6v−6D+8(2550−D))−D² .
```
The Gram with the upper bound substituted remains PSD (only a diagonal increases). This also gives a lower bound on weighted overlap adjacency independent of y: the two-mark x,w minor gives
```
wᵀAw ≥ D²/50 + 8D − 20400 + (127500−51D)²/889950.
```
Already this eliminates the same orders above 777 as the independent mover/survivor Schur complement, for a different reason. At v=775, D=483 the right side is greater than 19, so there must be a positive weighted edge sum on the repeat blocks; the prior charge estimate did not force any edges at all.

## Integer rounding after, not before, projection

Take z=(A+8I)y, an integer vector. Project onto the span of 1 and the centered (A+8I)x. Its predicted value at a vertex with c_i=j, outside the movers, is
```
P_j = (20400−2550j)v / 889950.
```
Indeed the constant is v/50, and the coefficient on c_i−51/50 is −51v/17799. The squared error of this exact real projection is 15(G_xx G_yy−G_xy²)/889950. On the v survivor entries, the sum of the integer z_i is a+8v. If that sum is Z, the least possible squared error against the common prediction P_0 is
```
v f(1−f) + v(Z/v−P_0)²,   f={Z/v}.
```
This follows by balancing the integer entries; it is equality only at adjacent integer values. On the singleton-deletion entries c_i=1, use the simpler squared distance of P_1 to the nearest integer. There are at least 3199−v−D such entries, since each repeat vertex accounts for at least one unit of D. The sum of these two nonnegative errors is a necessary lower bound on the projection error. Unlike the unmarked integer spectral cap, this sees the zero mover/survivor cut and both named location types simultaneously.

## Exact scan

Use the pentagon-safe short-path inequality a((a−v)²+v²)≤(v−1)v³, and the rooted maximum block cap 23 at budget 51 from the earlier screen. If the largest block has size b, each of its b movers partitions the N=51−b external movers into chunks ≤b−1. Write N=q(b−1)+r. Convexity bounds the external pairs used by these partitions by b[q binom(b−1,2)+binom(r,2)]. Every external pair not so covered is in a disjoint block and costs at least 2/b in D. The code also keeps the total pair bound D≥ceil(2550/b). It scans possible a, not actual graphs. This does not improve the conditional 51–56 imposed-pin interval, and it is not about the actual twelve-slot sextic.

```js
const ceil=(a,b)=>(a+b-1n)/b;
let hits=[];
for(let n=293;n<=914;n++){
 const v=BigInt(n),D=v-292n;
 let found=null;
 for(let A=6n*v+6n*D; A*((A-v)**2n+v*v)<=(v-1n)*v**3n; A+=2n){
  // Gram of positive eigenspace, scaled by 750.
  const mm=17799n,mr=-51n*v,mw=127500n-51n*D;
  const rr=50n*(A+8n*v)-v*v;
  const rw=50n*(A-6n*v)-v*D;
  const ww=50n*(A-6n*v-6n*D+8n*(2550n-D))-D*D;
  const L=889950n, P0=20400n*v, P1=17850n*v;
  const near=z=>{const f=z%L;return f<L-f?f:L-f;};
  const singleton=3199n-v-D;
  const Z=A+8n*v, rem=Z%v;
  // v times the squared error on the survivor coordinates, in denominator L².
  const errR=rem*(v-rem)*L**2n+(Z*L-v*P0)**2n;
  if(15n*(rr*mm-mr*mr)*L*v < errR+v*singleton*near(P1)**2n)continue;
  if(rr<0n || ww<0n || mm*rr<mr*mr || mm*ww<mw*mw || rr*ww<rw*rw)continue;
  const det=mm*rr*ww+2n*mr*mw*rw-mm*rw*rw-rr*mw*mw-ww*mr*mr;
  if(det>=0n){found=Number(A);break;}
 }
 if(found===null)continue;
 for(let t=2;t<=23;t++){
  const b=BigInt(t), N=51n-b, S=b-1n, q=N/S,r=N%S;
  const c=N*(N-1n)/2n-b*(q*S*(S-1n)/2n+r*(r-1n)/2n);
  const lower=ceil(2550n,b), lower2=b*N+b-1n+ceil(2n*(c>0n?c:0n),b);
  if(D>=lower&&D>=lower2)hits.push([n,t,found]);
 }
}
console.log(hits.length,Math.min(...hits.map(h=>h[0])),Math.max(...hits.map(h=>h[0])),[...new Set(hits.map(h=>h[1]))].sort((a,b)=>a-b));
```
