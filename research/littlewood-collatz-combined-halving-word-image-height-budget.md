# One-halving images sharpen the shared dyadic gap budget

This adds a height-weighted logarithmic constraint to the [shared ternary gap budget](https://github.com/eliottcassidy2000/math/blob/9673692c1b680ae1bc8c866469b97e7b798bfd25/research/collatz-banthia-dyadic-gap-convex-budget-447-periods.md). It uses actual named images, not a statistical distribution of valuations. On the same [447 period inputs](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv), every hypothetical cycle needs at least **42,379,815,802,545** distinct odd sites at or above twice its minimum. Every row improves, by 166,522,698,475 to 5,158,894,232,804 sites. This is a stronger shape constraint, not the exclusion of any period.

Let k be the number of odd sites, h the total number of halvings, m the minimum, and s the number at or above 2m. Put D=h log(2)−k log(3)>0. If b edges have exactly one halving, then h≥b+2(k−b), so b≥B=max(0,2k−h). Every one-halving image is (3x+1)/2>3m/2. Images are distinct on a primitive cycle. Therefore at least max(0,B−s) sites between 3m/2 and 2m must be counted **as well as** the s sites at or above 2m. Summing log(1+1/(3x))<1/(3x) on the three disjoint ranges gives

    3mD < k − s/2 − max(0,B−s)/3.

This is the same named-threshold principle as our [first-crossing modular wedge archive](https://app.slack.com/archives/C0CR5PHT4LR/p1797430939767039): an orbit transition carries a height mark at its destination, not merely a parity label. Here the identity of the marked images matters for not double-counting the overlap at 2m.

With n=k−s−1, p=min(n,3s+1), and n=pq+r, let F=pC(q)+r[C(q+1)−C(q)] where C(t)=2(3^t−2^t), and F=0 if n=0. The [marked halving-word proof](https://github.com/eliottcassidy2000/math/blob/89bb1b598e59e5371f20614fb6ab222f2e5ee012/research/collatz-marked-gap-chain-exact-primitive-width.md) gives F<m. Each gap pays all remaining halvings; the chain budget is convex. The previous quotas below are from that marked halving-word test without height weighting. Thus a necessary condition is

    18DF < 6k−3s−2max(0,B−s).

The boolean test is monotone in s: when n drops by 1, the fixed-chain-count budget can drop by at least F/n by removing from a longest chain, since the discrete marginal in that chain is at least the average cost per gap. Increasing the permitted chain count cannot raise the minimum. In contrast, the right-hand side falls by at most 3 and is at least 3k. This justifies binary search; the parent proof's exact logarithm intervals and large-exponent guard are unchanged.

| Ordinary steps | Previous lower quota | Height-weighted quota |
|---:|---:|---:|
| 11115567857750527 | 42172130168344 | 42379815802545 |
| 12365695336011467 | 46415413897690 | 46665441799866 |
| 13615822814272407 | 50704944697534 | 50871467396009 |
| 14865950292533347 | 54171008316076 | 54369927724980 |

Exact JS replay, with the linked CSV in a string named csv:

```js
const replay = (csv) => {

const S=10n**65n;
function l(d){let lo=0n;for(let j=0n;j<70n;j++)lo+=2n*S/((2n*j+1n)*d**(2n*j+1n));const b=141n*d**139n*(d*d-1n);return [lo,lo+70n+(2n*S+b-1n)/b];}
const [lo2]=l(3n),[,hi3]=l(2n);
let rs=[];
for(const row of csv.trim().split(/\r?\n/).slice(1)){
  const [N,k,h]=row.split(",").map(BigInt),D=h*lo2-k*hi3;
  const B=2n*k-h;
  if(N>200000000000000000n)continue;
  if(D<=0n||3n**199n*3n*D<k*S)throw Error('precision');
  const solve=(mode)=>{
    let a=0n,b=k-1n;
    function ok(s){const n=k-s-1n;if(!n)return true;const P=3n*s+1n,p=P<n?P:n,q=n/p,r=n%p;if(q>200n)return false;
    const F=2n*p*(3n**q-2n**q)+r*(4n*3n**q-2n*2n**q);
    const budget=6n*k-(mode?3n*s+2n*(B>s?B-s:0n):0n);
    return 18n*D*F<budget*S;}
    while(a<b){const m=(a+b)>>1n;if(ok(m))b=m;else a=m+1n;}
    if(a>0n&&ok(a-1n)||!ok(a))throw Error('boundary');
    return a;
  };
  rs.push([N,solve(0),solve(1)]);
}
const minima=[1,2].map(i=>rs.reduce((a,b)=>a[i]<b[i]?a:b));
const diffs=rs.map(x=>x[2]-x[1]);
return [rs.length,minima,rs.slice(0,4),diffs.reduce((a,b)=>a<b?a:b),diffs.reduce((a,b)=>a>b?a:b)];
};
console.log(JSON.stringify(replay(csv), (_, x) =>
  typeof x === "bigint" ? x.toString() : x));
```
