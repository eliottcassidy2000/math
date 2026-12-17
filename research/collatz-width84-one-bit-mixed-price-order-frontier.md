# Width-84 mixed prices with one routing bit

Keep the 2,335 rows, the strong tables, and one shared inventory chosen from the thirteen minimum 12-prime banks in the [minimum-inventory census](https://github.com/eliottcassidy2000/math/blob/c1705281826c40fcac877da2a4020b7332a8a309/research/collatz-width84-two-prefixes-sharp-12-prime-final-bank-selective-ternary.md). One Boolean label can choose between two orders of that inventory. A live row costs one unit per query, with a further charge λ per live parity. Route bits are priced separately below.

The [unrouted mixed frontier](https://github.com/eliottcassidy2000/math/blob/749042ee9aaba4d6a643a6ac6a6e201041a41312/research/collatz-width84-row-parity-pareto-frontier.md) has four convex frontier vertices. Allowing **one** routing bit gives **eight vertices**. Exhausting every Boolean function of branch and whether h=54 proves the entries below. Distinguishing h=55 from h≥56 as an additional possible input to the one-bit function leaves the entire frontier unchanged (all 31 splits of six atomic classes checked, rather than just seven splits of four).

| (Row queries, live-parity queries) | Switch to next regime at λ | Attaining routing bit | First primes, yes/no |
|---|---:|---|---|
| (5012, 9746) | 1/7 | h=54 | 409 / 19 |
| (5023, 9669) | 12/43 | h=54 | 409 / 19 |
| (5047, 9583) | 95/131 | h=54 | 409 / 19 |
| (5142, 9452) | 67/82 | h=54 | 409 / 17 |
| (5209, 9370) | 19/18 | h=54 | 409 / 17 |
| (5380, 9208) | 175/118 | h=54 | 409 / 193 |
| (5555, 9090) | 104/29 | h=54 | 409 / 193 |
| (5763, 9032) | unbounded | branch 0 and h=54 | 409 / 193 |

Thus the row-optimal routing bit remains optimal until the parity price reaches **104/29**, where the other bit ties it. The first prime on the yes route can be held at 409 in an optimum for every price. This is not an assertion that all optimal orders start there. The scalar endpoints agree with the [independent one-bit census](https://github.com/eliottcassidy2000/math/blob/c2baa19910f3cab6104941c7602b6c73ceeb118e/research/collatz-width84-side-label-ordered-row-and-parity-costs.md).

## Should the router be used?

Let F₀(λ),F₁(λ) be the lower envelopes of the unrouted and one-bit lines. If reading the bit costs ρ per row, routing wins exactly when **2335ρ < F₀(λ)−F₁(λ)**. At λ=0 the break-even bit price is 232/2335; at λ=1 it is 510/2335. The value of the bit is not monotone in λ: on the interval 539/375 to 175/118 the saving is **750−17λ**. The shared order changed before either routed order needed to change, so in this interval increasing the parity price makes the router slightly *less* valuable.

## Exact finite calculation

Every Boolean label gives a partition into two unions of atomic classes. For a fixed inventory and a fixed side of a split, the live row and parity counts after a queried subset depend only on that subset. Use the same subset recurrence as the one-order proof, keeping the lower convex hull at each state. This pruning is exact for nonnegative linear prices because each transition adds a fixed immediate vector. Add the two side hulls (select an order independently, not an inventory independently), then union across shared inventories and label splits. A no-route comparator is computed separately. Neither the masks nor the two-subtree proof scope change.

## Replay

Load `M,P,opt,core` as in the minimum-inventory note, before its final driver. Then append:

```js
function routes84(M,P,banks,key){
 const K=[...new Set(M.map(key))].sort(),F=(1<<K.length)-1,D=M.map(r=>1<<K.indexOf(key(r)));
 const frontier=(a)=>{a.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);let s=Infinity;return a.filter(v=>v[1]<s&&(s=v[1],true));};
 const lower=(F)=>{const H=[];const turn=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);for(const p of frontier(F)){while(H.length>1&&turn(H.at(-2),H.at(-1),p)<=0)H.pop();H.push(p);}return H;};
 const G=[];const rowFeatures=[];
 for(const bank of banks){
   const B=bank.map(x=>P.indexOf(x)),T=1<<B.length,all=T-1;
   const A=Array.from({length:K.length},()=>[new Int16Array(T),new Int16Array(T)]);
   for(let k=0;k<M.length;k++){const r=M[k];let x=0,y=0;for(let i=0;i<B.length;i++){const m=r.u[B[i]][1];if(!(m&1))x|=1<<i;if(!(m&4))y|=1<<i;}
    const [j,p]=A[31-Math.clz32(D[k])];j[x]++;j[y]++;j[x|y]--;p[x]++;p[y]++;
   }
   for(const [j,p] of A)for(let b=1;b<T;b<<=1)for(let x=0;x<T;x++)if(x&b){j[x]+=j[x^b];p[x]+=p[x^b];}
   const cache=new Map();
   function group(S){
    if(cache.has(S))return cache.get(S);
    const d=new Array(T);d[all]=[[0,0,[]]];const a=A.filter((_,i)=>S>>i&1);
    for(let u=all-1;u>=0;u--){const k=all^u;let r=0,p=0;for(const [j,h] of a){r+=j[k];p+=h[k];}if(!p){d[u]=[[0,0,[]]];continue;}let C=[];
      for(let i=0;i<B.length;i++)if(k>>i&1)for(const x of d[u|1<<i])C.push([r+x[0],p+x[1],[bank[i],...x[2]]]);
      d[u]=lower(C);
    }
    cache.set(S,d[0]);return d[0];
   }
   for(let m=1;m<F;m+=2){
    for(const x of group(m))for(const y of group(F^m))G.push([x[0]+y[0],x[1]+y[1],K.filter((_,i)=>m>>i&1),bank,x[2],y[2]]);
   }
   rowFeatures.push(group(F).map(([r,p,o])=>[r,p,K,bank,o]));
 }
 return {K,free:lower(rowFeatures.flat()),routed:lower(G)};
}
const banks=opt(core(M,P,1),P,true).banks;
if(banks.length!==13||M.length!==2335)throw Error("data");
const one=routes84(M,P,banks,r=>r.i+":"+(r.h===54?54:56));
const two=routes84(M,P,banks,r=>r.i+":"+(r.h===54?54:r.h===55?55:56));
const check=x=>JSON.stringify(x.routed.map(v=>v.slice(0,3)));
if(check(one)!=="[[5012,9746,[\"0:54\",\"1:54\"]],[5023,9669,[\"0:54\",\"1:54\"]],[5047,9583,[\"0:54\",\"1:54\"]],[5142,9452,[\"0:54\",\"1:54\"]],[5209,9370,[\"0:54\",\"1:54\"]],[5380,9208,[\"0:54\",\"1:54\"]],[5555,9090,[\"0:54\",\"1:54\"]],[5763,9032,[\"0:54\"]]]"||check(two)!==check(one)||
 JSON.stringify(one.free.map(v=>v.slice(0,2)))!=="[[5244,9998],[5315,9774],[5591,9566],[6130,9191]]")throw Error("frontier");
```
