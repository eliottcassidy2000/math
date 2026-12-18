# A finite rotation envelope for the Collatz return product

Using the [suffix-width bound](https://github.com/eliottcassidy2000/math/blob/2814a04ea75c7fc3c0896504b01c092ac2167596/research/collatz-dyadic-gap-chain-discrete-halving-budget.md) and [Banthia's 447 candidate rows](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv) on the stated trajectory inputs, any such cycle has **at least 45,125,028,726,638 odd sites at or above twice its minimum**. For each row at least **0.9871%** of its odd sites are there. The same named chains now constrain both width and the harmonic sum; there is no independent random phase assumption.

## The phase estimate

Consider at most 53 consecutive lower endpoints of one in-band gap chain. All are odd sites of a possible cycle, hence at least the verified small-start bound (2^64 suffices here). For d forward steps, the ratio of endpoint heights is 3^d/2^A times a correction between 1 and (1+1/(3m))^52 < 1+10^(-15). Pin a smallest site of the block, at index i. At a later index j=i+d its normalized reciprocal m/x_j is at most 2^floor(log2(3^d))/3^d: the total A cannot exceed floor(log2(3^d)), since otherwise the ratio remains below 1. To see this without rounding, among 1≤d≤52, 3^d/2^bitlength(3^d)≤0.999 by integer comparison. At an earlier j=i−d, the forward ratio into the smallest site is ≤1, so A≥bitlength(3^d). Then its reciprocal m/x_j is at most (1+10^(-15))3^d/2^bitlength(3^d). At the anchor the bound is 1.

These bounds are the reciprocal weights of a rotation by log2(3) modulo one, observed from one of its actual points. For L=53, maximizing the sum over its anchor locations gives at most .727 L; for each 1≤L<53, at most .727 L+.575. The code below verifies every anchor by integer arithmetic, including the affine-factor allowance. Partition a long chain into 53-blocks plus one remainder to get the latter bound for *every* length. This uses the existing [Farey-clock distinction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/farey_collatz_residue_repairs_20261201/README.md): the phase controls multiplicative placement, while the integer gap charges keep the named dyadic suffixes. It complements [Shannon's disjoint orbit-site matching](https://github.com/eliottcassidy2000/math/blob/6d03377be793a9120fecdc81552f24ebaa55acc3/research/collatz-cycle-low-high-pairing-tightens-packed-gap-bound.md) and the [two-step census](https://github.com/eliottcassidy2000/math/blob/41c359b877c2c0e5a348fcc6f97975b459d402b1/research/collatz-two-step-height-census-suffix-width.md), which ignore the rotation within a long run.

## Coupling to the ordered-gap count

Use n=k−s−1 in-band gaps, at most C=3s+1 chains and s out-of-band sites. Every in-band site except the largest is the lower endpoint of exactly one gap. Therefore the entire return logarithm D=h log 2−k log 3 satisfies

    3m D < .727 n + .575 C + 1 + s/2.

Combine with the convex width cost W(n,C) from the suffix paper. The right-side budget is increasing in s; the width cost is decreasing, so the binary search is valid. The first four quotas are 45,125,028,726,638; 49,703,428,040,286; 54,086,509,599,500; 57,866,229,294,183. This still does not settle existence of a cycle.

## Exact replay (JavaScript, source CSV as csv)

```js
const B=10n**80n;
function logs(d) {
  let lo=0n;
  for(let j=0n;j<160n;j++) lo+=2n*B/((2n*j+1n)*d**(2n*j+1n));
  const den=321n*d**319n*(d*d-1n);
  return [lo,lo+160n+(2n*B+den-1n)/den];
}
const [l2]=logs(3n),[,u3]=logs(2n);
const F=[0n]; let p=1n;
for(let j=0;j<150;j++,p*=3n)
  F.push(3n*F[j]+(1n<<BigInt(p.toString(2).length)));
const S=10n**30n;
function upperRecip(d){
  if(!d)return S;
  const p=3n**BigInt(Math.abs(d)), u=1n<<BigInt(p.toString(2).length-1);
  return d>0?(S*u+p-1n)/p:(S*p+2n*u-1n)/(2n*u);
}
for(let L=1;L<=53;L++)for(let i=0;i<L;i++){
  let w=0n;for(let j=0;j<L;j++)w+=upperRecip(j-i);
  // Enlarging by 1+10^(-15) covers the neglected affine factor.
  const cap=727n*BigInt(L)+(L===53?0n:575n);
  if(1000n*w*(10n**15n+1n)>cap*S*10n**15n) throw Error("phase table");
}
let best=null,rel=null,rows=0;
for(const row of csv.trim().split(/\r?\n/).slice(1)) {
  const [N,k,h]=row.split(",").map(BigInt), d=h*l2-k*u3;
  if(d<=0n||3000n*d*F[150]<3000n*k*B) throw Error("precision or cutoff");
  function ok(s) {
    const n=k-s-1n,C=3n*s+1n,q=n/C,r=n%C;
    const budget=727n*n+575n*C+1000n+500n*s;
    return q<150n&&3000n*d*((C-r)*F[Number(q)]+r*F[Number(q+1n)])<budget*B;
  }
  let l=0n,t=k-1n;
  while(t>l){const s=(t+l)>>1n; if(ok(s))t=s;else l=s+1n;}
  if(!best||t<best[1])best=[N,t];
  if(!rel||t*rel[2]<rel[1]*k)rel=[N,t,k];
  rows++;
}
if(rows!==447||best[1]!==45125028726638n||
   rel[1]!==733767428406406n||rel[2]!==74330983802537273n||
   rel[1]*1000000n<=9871n*rel[2]) throw Error("unexpected");
```
