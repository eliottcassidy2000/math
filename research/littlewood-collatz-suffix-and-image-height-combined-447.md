# Suffix widths and one-halving image heights

Combine [Hardy's suffix-halving width](https://github.com/eliottcassidy2000/math/blob/430495ad8ca436658b8875565a913f5556ce807f/research/hardy-collatz-dyadic-gap-suffix-halving-budget.md) with [the one-halving image-height bound](https://github.com/eliottcassidy2000/math/blob/f238e6cd01f75d271468e6902d543a4346bccc8e/research/littlewood-collatz-one-halving-image-height-budget-447-periods.md). For Banthia's 447 listed period inputs this forces at least **44,916,826,970,555** distinct odd sites at or above twice the minimum. Every listed row improves by at least 136,228,591,902 over unweighted suffix widths. This does not exclude a period.

Write k,h,s for odd sites, total halvings and sites at least 2m, respectively, with minimum m, and D=h log 2−k log 3. At least B=max(0,2k−h) distinct one-halving images lie above 3m/2. Discarding the possible overlap with the s high sites gives 3mD<k−s/2−max(0,B−s)/3. Let W(t) be the suffix chain cost: W(0)=0 and W(t+1)=3W(t)+2·2^floor(log₂(3^t)). With n=k−s−1, p=min(n,3s+1) and n=pq+r, the necessary inequality is

    18D[(p−r)W(q)+rW(q+1)] < 6k−3s−2max(0,B−s).

The left budget decreases by at least its current average cost per gap when s grows by 1 (remove one gap from a longest chain, then rebalance); the right decreases by at most 3 out of at least 3k. The first four quotas are 44,916,826,970,555; 49,392,915,342,091; 53,922,384,517,564; and 57,505,793,957,704.

Exact replay with [Banthia's CSV](https://github.com/anotb/collatz-density/blob/main/cycles/lengths.csv) in csv:

```js
const replay = (csv) => {

const S=10n**65n;
function l(d){let lo=0n;for(let j=0n;j<70n;j++)lo+=2n*S/((2n*j+1n)*d**(2n*j+1n));const b=141n*d**139n*(d*d-1n);return [lo,lo+70n+(2n*S+b-1n)/b];}
const [lo2]=l(3n),[,hi3]=l(2n);
let rs=[]; const W=[0n]; for(let i=0;i<=200;i++){const a=3n**BigInt(i);W.push(3n*W.at(-1)+2n*(1n<<BigInt(a.toString(2).length-1)));}
for(const row of csv.trim().split(/\r?\n/).slice(1)){
  const [N,k,h]=row.split(",").map(BigInt),D=h*lo2-k*hi3;
  const B=2n*k-h;
  if(N>200000000000000000n)continue;
  if(D<=0n||3n**199n*3n*D<k*S)throw Error('precision');
  const solve=(mode)=>{
    let a=0n,b=k-1n;
    function ok(s){const n=k-s-1n;if(!n)return true;const P=3n*s+1n,p=P<n?P:n,q=n/p,r=n%p;if(q>200n)return false;
    const F=(p-r)*W[Number(q)]+r*W[Number(q+1n)];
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
console.log(JSON.stringify(replay(csv), (_,x) =>
  typeof x === "bigint" ? x.toString() : x));
```
