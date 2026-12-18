# The 110 return runs tax the Collatz cycle's reciprocal budget

On [Banthia's stated trajectory and period inputs](https://github.com/anotb/collatz-density/blob/7c2ce7463fe6704c93c3d4f45f4f603062c4c1d4/cycles/README.md), any nontrivial positive cycle has at least **45,113,648,486,133 distinct odd sites at or above twice its minimum**. This is a shape restriction, not an elimination of a listed period or a proof of convergence.

The new input is a reciprocal-sum inequality. It is independent of the charging of rank gaps, and combines with [Hardy's suffix-halving budget](https://github.com/eliottcassidy2000/math/blob/430495ad8ca436658b8875565a913f5556ce807f/research/hardy-collatz-dyadic-gap-suffix-halving-budget.md). It is not merely a charge for the presence of high sites.

## Low dominoes and the compulsory buffer

Write T(x)=(3x+1)/2^a on odd positive integers, with a=v₂(3x+1). Let m≥1000 be the cycle's minimum, k its odd-site count and s the count of odd sites x≥2m. Put W(x)=m/x. Call x low when 3x+1<4m. Every low x has a=1, because a≥2 would drop below m. Pair x with y=T(x)=(3x+1)/2. This y is not low, and y<2m. Pairs are disjoint because T is a permutation of the cycle.

Group consecutive low pairs in cyclic time into maximal runs of r pairs, and append the first site after each run as its buffer z. That site is neither low nor the image of a low, since its predecessor is the final y of the run. Different runs therefore have disjoint buffers. If y goes to another low x', its a must be 2: a=1 would send y above 2m, whereas a≥3 would send it below m. In fact, whenever z in the buffer position belongs to [m,2m), that same a=2 is required. Thus internal returns use x'=(9x+5)/8, literally the archived [shortcut word 110 and affine clock](https://github.com/eliottcassidy2000/math/blob/8305e60930952c16566f75d26e8a62befbd40de4/research/collatz-fermat-factor-641-receipt-clock-and-prime-run-obstruction.md). Since (9/8)^3>4/3, there are at most three low pairs in a run; a cyclic sequence entirely made of pairs is likewise impossible. Here the old ascending word supplies a *cost per block*, rather than just a count of observed words.

A pair's W-sum at x is at most 5m/(3x). The successive x increase by more than 9/8. The total allowance for a run and its buffer is 3(2r+1)/4 minus 1/12 if the buffer is high:

- If z≥2m, its cost including the 1/12 surcharge is at most 7/12. The first pair costs at most 5/3, so the initial total is 9/4. Each next pair costs at most (5/3)(8/9)=40/27<3/2.
- Otherwise z=(9x_last+5)/8 and, as it is not low, 3z+1≥4m. Thus x_last≥(32m−23)/27. Also W(z)≤3000/3999. For r=1 the total is at most (5/3)(27000/31977)+3000/3999<9/4. For r=2, the first low x is at least (256m−319)/243 by inverting the return once, so the total is at most (85/27)(243000/255681)+3000/3999<15/4. For r=3 the geometric estimate alone gives 1085/243+3000/3999<21/4.

Every site outside the blocks is not low, and pays at most 3/4 unless it is in [(4m−1)/3,4m/3), which contains at most one integer; its excess is less than 1/1000. A high leftover pays at most 1/2, also honoring the 1/12 surcharge. Hence

    Σ W(x) ≤ 3k/4 − s/12 + 1/1000.
    m < (3k/4 − s/12 + 1/1000) / (3(h log 2 − k log 3)).

The last implication uses the exact cycle product followed by log(1+u)<u. The archived clock is used with its integer carry +5, not merely its slope modulo an odd table.

## Exact replay and unlisted periods

Use the [pinned 447-row CSV](https://github.com/anotb/collatz-density/blob/7c2ce7463fe6704c93c3d4f45f4f603062c4c1d4/cycles/lengths.csv) as csv below. The old gap cost G(s), with convexly balanced chains, decreases as s increases. First get a valid lower quota s₀ from the unweighted product, then substitute s₀ into the new reciprocal upper bound and recompute. Iterating only valid lower quotas avoids any monotonicity assumption about the difference of two moving budgets.

```js
const S=10n**65n;
function logs(d){
  let lo=0n;
  for(let j=0n;j<70n;j++)lo+=2n*S/((2n*j+1n)*d**(2n*j+1n));
  const den=141n*d**139n*(d*d-1n);
  return [lo,lo+70n+(2n*S+den-1n)/den];
}
const [lo2]=logs(3n),[,hi3]=logs(2n),F=[0n];
for(let l=1;l<=200;l++){
  const v=3n**BigInt(l-1);
  F.push(3n*F.at(-1)+2n*(1n<<BigInt(v.toString(2).length-1)));
}
let rows=0,best=null;
for(const row of csv.trim().split(/\r?\n/).slice(1)){
  const [N,k,h]=row.split(",").map(BigInt),D=h*lo2-k*hi3;
  if(D<=0n||3n*D*F[200]<=k*S)throw Error("precision or cutoff");
  function quota(A,B){
    let lo=0n,hi=k-1n;
    while(lo<hi){
      const s=(lo+hi)/2n,n=k-s-1n,p=n<3n*s+1n?n:3n*s+1n;
      const q=n/p,r=n%p;
      if(q>=200n){lo=s+1n;continue;}
      const w=(p-r)*F[Number(q)]+r*F[Number(q+1n)];
      if(3n*B*D*w<A*S)hi=s;else lo=s+1n;
    }
    return lo;
  }
  let floor=quota(k,1n);
  for(let i=0;i<5;i++){
    const next=quota(9000n*k-1000n*floor+12n,12000n);
    if(next===floor)break;
    if(next<floor||i===4)throw Error("unexpected fixed-point iteration");
    floor=next;
  }
  if(best===null||floor<best[1])best=[N,floor];
  rows++;
}
if(rows!==447||best[0]!==11115567857750527n||best[1]!==45113648486133n)
  throw Error("replay mismatch");
```

Beyond the CSV cutoff, Banthia's h/k<8/5 gives k>7.6·10^16. Use the original [longest-chain inequality](https://github.com/eliottcassidy2000/math/blob/35ea5ed9f011535640032cead5f6d21c355ccb27/research/collatz-ordered-gap-graph-dyadic-band-exclusion.md) and [Rhin's logarithmic estimate as given in Simons–de Weger, Lemma 12](https://math.deweger.net/papers/%5B35a%5DSidW-3n%2B1-v1.44%5B2010%5D.pdf#page=10). The same argument as in Hardy's tail gives 1+log₃(m/2)<1+(14.3 log k+6.65)/1.09. The latter bound divided by k decreases beyond K₀=7.6·10^16, and its value before dividing at K₀ is below 520. For s≤45,113,648,486,132 the required ratio (s+1)/k+(3s+1)(1+log₃(m/2))/k is therefore at most [s+1+520(3s+1)]/K₀<1, a contradiction. We did not rerun the upstream Collatz trajectories.
