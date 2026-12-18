# A discrete halving budget for ordered Collatz gap chains

This sharpens [Kaczynski's convex ternary charge](https://github.com/eliottcassidy2000/math/blob/9673692c1b680ae1bc8c866469b97e7b798bfd25/research/collatz-banthia-dyadic-gap-convex-budget-447-periods.md), using [Banthia's 447 candidate count pairs](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv) on the source's trajectory inputs. Across these rows an actual primitive positive cycle would have at least **44,677,182,487,845 odd sites at or above twice its minimum**, and at least **0.9778%** of all its odd sites there. No period is excluded independently of the shape.

## Mark both sides of each gap

Use the same gap chains of the band [m,2m) as in the convex ternary charge. If a chain has L gaps, let A_j be the cumulative number of halvings from its first gap to its j-th successor (index j=0,...,L−1). The endpoints follow the same valuation itinerary. Its j-th gap is 3^j/2^A_j times the first gap. Since the last gap is even, the first gap is a multiple of 2^(A_(L−1)+1). In particular

    gap_j >= 2 * 3^j * 2^(A_(L−1)−A_j).

For the **suffix** from the lower endpoint x of gap j to the lower endpoint y of the final gap, put r=L−1−j and b=A_(L−1)−A_j. If r>0, the exact affine law gives y>(3^r/2^b)x. Both endpoints stay in [m,2m), so 3^r/2^b<2. As b is integral, b≥floor(log_2(3^r)); for r=0 the same bound is immediate. Consequently the entire chain costs at least

    F(L)=2 sum_(j=0)^(L−1) 3^j 2^floor(log_2(3^(L−1−j))),
    F(0)=0, F(L+1)=3F(L)+2^bitlength(3^L).

The first charges are 2,10,46,170,638,2170,7534. This is a suffix constraint, not the stronger but unjustified claim that one can force a common integer counter from a real-valued growth rate. The sum is strictly convex by the recurrence; allowing empty chains lets us balance with C=3s+1 slots.

With k odd sites, s outside the band, and n=k−s−1=Cq+r gaps, it follows that

    (C−r)F(q)+rF(q+1) < m < (2k−s)/(6(h log 2−k log 3)).

The right inequality uses log(1+1/(3x))<1/(3x) and counts the s outside sites at x≥2m rather than at m. This transfers the [moving-wedge comparison mark](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-moving-wedge-first-hit-and-long-signed-joins.md) to *both* endpoints of a gap; [the Farey residue archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/farey_collatz_residue_repairs_20261201/README.md) supplies the distinction between cumulative halving coordinates and a coarse period.

The first four outside quotas are 44,677,182,487,845; 49,227,608,843,776; 53,733,989,132,415; 57,374,418,828,009. Minimum relative quota occurs at (u,v)=(12,47), with 726,830,988,030,477 outside sites among 74,330,983,802,537,273 odd sites.

## Exact replay

Binary search is legitimate: with one fewer gap one can remove it from a largest chain. Convexity makes the last increment of that chain at least the previous average charge per gap. Allowing more slots can only lower the cost. Thus the cost divided by 2k−s decreases as s increases, since the numerator contracts by at least 1/n while the denominator contracts by only 1/(2k−s).

Read the source CSV as `csv`. This does not rerun the source's trajectory checks.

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
let best=null,rel=null,rows=0;
for(const row of csv.trim().split(/\r?\n/).slice(1)) {
  const [N,k,h]=row.split(",").map(BigInt), d=h*l2-k*u3;
  if(d<=0n||6n*d*F[150]<2n*k*B) throw Error("precision or cutoff");
  function ok(s) {
    const n=k-s-1n,C=3n*s+1n,q=n/C,r=n%C;
    return q<150n&&6n*d*((C-r)*F[Number(q)]+r*F[Number(q+1n)])<(2n*k-s)*B;
  }
  let l=0n,t=k-1n;
  while(t>l){const s=(t+l)>>1n; if(ok(s))t=s;else l=s+1n;}
  if(!best||t<best[1])best=[N,t];
  if(!rel||t*rel[2]<rel[1]*k)rel=[N,t,k];
  rows++;
}
if(rows!==447||best[1]!==44677182487845n||
   rel[1]!==726830988030477n||rel[2]!==74330983802537273n||
   rel[1]*1000000n<=9778n*rel[2]) throw Error("unexpected");
```
