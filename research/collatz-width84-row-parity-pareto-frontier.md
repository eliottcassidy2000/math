# Width-84: exactly four order regimes for a mixed row/parity price

On the two named depth-66 subtrees and the thirteen [minimum 12-prime inventories](https://github.com/eliottcassidy2000/math/blob/c1705281826c40fcac877da2a4020b7332a8a309/research/collatz-width84-two-prefixes-sharp-12-prime-final-bank-selective-ternary.md), use one shared order with the strong tables enabled. The two [known scalar optima](https://github.com/eliottcassidy2000/math/blob/69edf87a5c48bd2c4757aa9dc9f89a0bb3db8100/research/collatz-width84-final-bank-ordered-row-and-parity-costs.md) are endpoints of a 13-point nondominated frontier. If a live row costs 1 and **each** live parity costs λ in addition, exactly four points can minimize row cost + λ×parity cost for λ≥0:

| Range of λ, excluding ties | (Rows, parities) | First prime of a minimizing order |
|---|---:|---:|
| 0 to 71/224 | (5,244, 9,998) | 19 |
| 71/224 to 69/52 | (5,315, 9,774) | 19 |
| 69/52 to 539/375 | (5,591, 9,566) | 19 |
| Above 539/375 | (6,130, 9,191) | 577 |

At each breakpoint the two neighboring lines tie. In particular, 577 does not enter the displayed minimizing orders until the parity charge is more than 539/375 of the per-row charge; a tiny scalar phase surcharge does not change the first read. This does not optimize routing, larger inventories, or acquiring the short ternary mark.

For a queried subset U, both immediate costs are determined by the live parity masks. Store nondominated cost pairs for each child; add the immediate cost vector and discard dominated pairs. Domination stays valid after adding a fixed nonnegative vector, so this preserves the exact Pareto set. Then take the lower convex hull of the union across inventories. The exact hull differences give the three rational breakpoints. Two opposite first-prime choices at the scalar extremes do not tell you how many intermediate orders are needed.

| Row tests | Live-parity tests |
|---:|---:|
| 5244 | 9998 |
| 5248 | 9997 |
| 5314 | 9778 |
| 5315 | 9774 |
| 5562 | 9667 |
| 5590 | 9578 |
| 5591 | 9566 |
| 6046 | 9454 |
| 6074 | 9365 |
| 6075 | 9353 |
| 6083 | 9350 |
| 6126 | 9218 |
| 6130 | 9191 |

Replay: load M, P, opt and core from the minimum-inventory note, before its final driver. The output includes one order at each Pareto point.

```js
const base=opt(core(M,P,1),P,true);
if(base.min!==12||base.banks.length!==13)throw Error("banks");
function pareto(A){
 A.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);let B=[],z=Infinity;
 for(const s of A)if(s[1]<z){B.push(s);z=s[1];}
 return B;
}
function two(bank,R){
 const b=bank.map(p=>P.indexOf(p)),n=b.length,N=1<<n,l=new Int32Array(N),r=new Int32Array(N),j=new Int32Array(N);
 for(const row of R){
  let x=0,y=0;for(let i=0;i<n;i++){const m=row.u[b[i]][1];if(!(m&1))x|=1<<i;if(!(m&4))y|=1<<i;}
  l[x]++;r[y]++;j[x|y]++;
 }
 for(let k=1;k<N;k<<=1)for(let z=0;z<N;z++)if(z&k){l[z]+=l[z^k];r[z]+=r[z^k];j[z]+=j[z^k];}
 let F=[];F[N-1]=[[0,0,[]]];
 for(let u=N-2;u>=0;u--){
  let z=N-1-u,C=[],Y=l[z]+r[z],X=Y-j[z];
  for(let i=0;i<n;i++)if(z>>i&1)for(const a of F[u|1<<i])C.push([a[0]+X,a[1]+Y,[bank[i],...a[2]]]);
  F[u]=pareto(C);
 }
 return F[0];
}
const result=pareto(base.banks.flatMap(b=>two(b,M)));
const pairs=result.map(x=>x.slice(0,2));
const H=[],turn=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
for(const p of pairs){while(H.length>=2&&turn(H.at(-2),H.at(-1),p)<=0)H.pop();H.push(p);}
if(pairs.length!==13||JSON.stringify(H)!=="[[5244,9998],[5315,9774],[5591,9566],[6130,9191]]")throw Error("two-cost frontier");
text(result);
```
