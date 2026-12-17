# Width-84 live-parity read cost is optimal even with the whole prime menu

On the [two width-84 depth-66 subtrees](https://github.com/eliottcassidy2000/math/blob/e787ebd6942e7a53d771c67220b8fe73c8079247/research/collatz-width84-two-residual-prefix66-subtrees.md), charge one unit for each surviving exponent-parity state tested at the next prime. Keep the [parity quotient](https://github.com/eliottcassidy2000/math/blob/529f9d561dad7e1981fde9489a79ecfe794e3784/research/collatz-width84-eight-old-labels-collapse-to-one-parity-bit.md) and use the frozen ternary exponent classes modulo 18, {1,10} and {4,13}, on the two subtrees respectively. They are prefix labels, not per-leaf lift costs.

| Population | Initial live parity states | Optimal total parity tests | One optimal order |
|---|---:|---:|---|
| First subtree | 2,384 | 4,677 | 577,769,19,31,73,5,17,193,97 |
| Second subtree | 2,286 | 4,450 | 577,193,97,11,31,769,17,5,127,7,19 |
| Both with one order | 4,670 | 9,191 | 577,193,769,31,97,5,11,17,73,19,127,7 |

The shared optimum of 9,191 agrees with the [order optimum across minimum inventories](https://github.com/eliottcassidy2000/math/blob/69edf87a5c48bd2c4757aa9dc9f89a0bb3db8100/research/collatz-width84-final-bank-ordered-row-and-parity-costs.md), but the lower bound here ranges over **all fixed orders in the entire 5–769 prime menu, even if more than 12 primes are used**. Using the branch label saves 64 parity tests. All three optima are reached by greedily removing the most currently live parity states (breaking ties by prime in the increasing construction order), and then proved optimal by exhaustive pruning. This is a cost model for the final stage only; it neither prices the coarse bank nor closes more subtrees.

The quotient stores *one varying bit*, not just a congruence mod 2. The odd and even states must still map to their original projected dyadic representatives (23573 and 64920 respectively), modulo the relevant gcd with the period. Project the frozen ternary class similarly. Dropping those fixed lift data would leave 13 wrongly surviving parity cells.

For the lower bound, a state set S costs |S| for the next prime. Replace a dominated rejection mask by a superset at the same point. Sort the individual remaining rejection sizes and pretend they cover disjoint states: the resulting sum of residual live counts is a lower bound. Memoize the least cost paid at a given S. This is the [earlier ordered audit](https://github.com/eliottcassidy2000/math/blob/a0a8df06162d93f684432bc345152c5edbc7c74c/research/hardy-collatz-width83-minimum-total-ordered-gate-reads.md), now counting separate live parity states instead of whole rows.

## Replay

Load `rows` from the pinned width-84 code, omitting its final driver, and append:

```js
const p84=[];for(let p=5;p<=769;p+=2){let ok=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){ok=false;break}if(ok)p84.push(p);}
const md84=(x,p)=>Number((x%BigInt(p)+BigInt(p))%BigInt(p));
const pw84=(a,k,p)=>{let x=1;for(;k;k>>=1,a=a*a%p)if(k&1)x=x*a%p;return x;};
const gcd84=(a,b)=>b?gcd84(b,a%b):a;
const P84=p84.map(p=>{
 const d=p+(pw84(6,(p-1)/2,p)===1?-1:1),g=gcd84(d,18),z=gcd84(d,131072),S=Array.from({length:g},()=>[new Set,new Set]),sq=new Uint8Array(p);
 let a=1,b=1;for(let e=0;e<d;e++){if(e%z===64920%z)S[e%g][0].add(b*b%p);if(e%z===23573%z)S[e%g][1].add(b*b%p);[a,b]=[(5*a+12*b)%p,(2*a+5*b)%p];}
 for(let j=0;j<p;j++)sq[j*j%p]=1;
 return {p,g,S:S.map(r=>r.map(t=>[...t])),sq};
});
const MK=rows.map(r=>{
 const Par=r.i===0?[10,1]:[4,13],F=BigInt(r.F),A=BigInt(r.A),B=BigInt(r.B);
 return P84.map(({p,g,S,sq})=>{
  const u=md84(F*A,p),v=md84(F*B,p);
  return Par.map(e=>+S[e%g][e%2].every(x=>!sq[(u*x+v)%p]));
 });
});
const c=Array.from({length:128},(_,i)=>i.toString(2).replaceAll("0","").length);
const pc=x=>{let a=0;for(const s of x.toString(16))a+=c[parseInt(s,16)];return a};
function bank(side){
 const ix=rows.flatMap((r,i)=>side===null||side===r.i?[i]:[]);
 const n=ix.length*2,F=(1n<<BigInt(n))-1n;
 const all=P84.map(({p},k)=>[p,ix.reduce((m,i,j)=>m|(BigInt(MK[i][k][0]+2*MK[i][k][1])<<BigInt(2*j)),0n)]);
 const B=all.filter(([p,m],i)=>m&&!all.some(([q,n],j)=>j!==i&&(m|n)===n&&(m!==n||q<p)));
 let R=F,acc=0,path=[];
 while(R){const L=B.map(([p,m])=>[p,R&m]).sort((a,b)=>pc(b[1])-pc(a[1]));const [p,m]=L[0];if(!m)throw Error("uncovered");acc+=pc(R);R^=m;path.push(p);}
 let best=acc,path0=path,vis=0,lb=0;const mem=new Map;
 function go(R,acc,path){
  if(!R){if(acc<best){best=acc;path0=path;}return;}
  if((mem.get(R)??Infinity)<=acc)return;mem.set(R,acc);vis++;
  const rem=pc(R), val=acc+rem;if(val>=best)return;
  const A=B.map(([p,m])=>[p,R&m]).filter(x=>x[1]).map(([p,m])=>[p,m,pc(m)]).sort((a,b)=>b[2]-a[2]);
  let need=rem,L=val;for(const [,m,n] of A){need-=n;if(need<=0)break;L+=need;}
  if(!acc)lb=L;if(L>=best)return;
  for(let j=0;j<A.length;j++){
   const [p,m,n]=A[j];if(val+rem-n>=best)break;
   if(A.slice(0,j).some(([,t])=>(m|t)===t))continue;
   go(R^m,val,path.concat(p));
  }
 }
 go(F,0,[]);
 return {side,n,nd:B.length,vis,best,initial:path,lb,greedy:acc,order:path0};
}
const answer=[0,1,null].map(bank);
if(String(answer.map(r=>r.best))!=="4677,4450,9191")throw Error("ordered cost");
```
