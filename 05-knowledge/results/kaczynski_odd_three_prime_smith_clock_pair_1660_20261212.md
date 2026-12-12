# Three odd clock primes: 576 with fixed sites, 1660 for genuine Moore cycles

The [460-site result](./kaczynski_odd_moore_smith_clock_pair_460_20261212.md) uses five different odd primes. Restrict the common prime bank to at most three odd primes. For exact agreement on all single-prime Smith probes at all powers, distinct clocks now require **576** sites if fixed sites are allowed and **1660** if all cycles are genuine odd Moore cycles. Both minima are unique up to exchanging the two clocks.

The first optimum is the corner trade Q_315−4Q_105. The genuine-cycle optimum is
```
2Q_525 − Q_315 − Q_735.
```
The prime bank is {3,5,7}. The two clocks are
```
(3,7,15,25,25,35,45,63,147,245,525,525)
(5,5,9,21,21,49,75,75,175,175,315,735).
```
The singleton cancels because 2−1−1=0. The three corner state weights are 192 for 315=9·5·7, 288 for 525=3·25·7, and 384 for 735=3·5·49; twice the middle is precisely the sum of both outer weights. This is the common-prime replacement for the intersection of two different prime triples. The first mixed d=15 preserves rational ranks and changes the 7-primary torsion order by a factor 7^8 (the valuation changes −8 on the displayed first side).

For the lower bound, under a fixed bank of exactly three primes each allowed length has at most three support coordinates, regardless of state size. The product-basis argument from the 460-site proof applies unchanged. Enumerate all 91 odd prime triples of product at most 1660, and the signed three-prime top coefficients using their opposite individual state budgets. There are 4,101 vectors across these banks and 194 nonzero zero-charge vectors before full expansion. The only expanded costs ≤1660 with no singleton are the two opposite signs above. The two smallest unfiltered costs are 576, of one opposite-sign pair. Fewer than three prime coordinates cannot support a nonzero zero-marginal trade.

## Replay

```js

'use strict';
const check=(b,m)=>{if(!b)throw Error(m)};
const search=(N,restrict)=>{const f=n=>{let a=[];for(let p=2;p<=n;p++)if(n%p===0){let u=1;while(n%p===0){n/=p;u*=p}a.push([p,u])}return a};
const rows=Array.from({length:(N+1)>>1},(_,i)=>2*i+1).map(n=>[n,f(n)]).filter(([n,a])=>a.length===3&&(!restrict||a.every(([p,u])=>restrict.includes(p)))).map(([n,a])=>[n,a.map(x=>x[1]),a.reduce((s,[p,u])=>s*(u-1),1)]);const c=Array(N+1).fill(0),u=Array(rows.length).fill(0);let total=0,balanced=0,wins=[];
function dfs(i,P,M,z){if(i===rows.length){total++;if(z!==0||P+M===0)return;balanced++;c.fill(0);rows.forEach(([n,f],j)=>{if(u[j]) for(let m=0;m<8;m++){let d=1,s=-1;for(let b=0;b<3;b++)if(m>>b&1){d*=f[b];s*=-1}c[d]+=s*u[j]}});let sum=c.reduce((s,a,n)=>s+n*Math.max(a,0),0);if(sum<=N)wins.push({sum,list:u.map((a,j)=>a?[rows[j][0],a]:null).filter(Boolean),A:c.flatMap((a,n)=>a>0?Array(a).fill(n):[]),B:c.flatMap((a,n)=>a<0?Array(-a).fill(n):[])});return;}
const [n,f,z0]=rows[i];for(let a=-Math.floor((N-M)/n);a<=Math.floor((N-P)/n);a++){u[i]=a;dfs(i+1,P+n*Math.max(a,0),M+n*Math.max(-a,0),z+a*z0);}
}
dfs(0,0,0,0);return {rows:rows.length,total,balanced,wins}};


const N=1660, primes=[];
for(let p=3;p<N;p+=2)if(!primes.some(q=>q*q<=p&&p%q===0))primes.push(p);
let triples=0,total=0,balanced=0,W=[];
for(let a=0;a<primes.length;a++)for(let b=a+1;b<primes.length;b++){
 if(primes[a]*primes[b]**2>N)break;
 for(let c=b+1;c<primes.length;c++){
  if(primes[a]*primes[b]*primes[c]>N)break;triples++;
  const r=search(N,[primes[a],primes[b],primes[c]]);total+=r.total;balanced+=r.balanced;W.push(...r.wins);
 }
}
const V=W.filter(x=>!x.A.includes(1)&&!x.B.includes(1));
check(triples===91&&total===4101&&balanced===194&&W.length===64,'census');
check(V.length===2&&V.every(v=>v.sum===1660),'genuine cycles');
check(JSON.stringify(V[0].list)==='[[315,-1],[525,2],[735,-1]]','packet');
const L=W.map(x=>x.sum).sort((a,b)=>a-b);
check(L.slice(0,3).join()==='576,576,816','with fixed sites');
console.log(V);

```
