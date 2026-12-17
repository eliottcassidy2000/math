# One-erasure guard census for all ten span-116 witnesses

This compares the [ten actual span-116 intervals](https://github.com/eliottcassidy2000/math/blob/49e94addc60ff6816c67b423c751a342510b91fc/research/littlewood-gilbreath-actual-span116-optimum-and-first-start.md) after one guard's report may be erased. A guard reports divisibility by its named prime at all omitted offsets it hits. Require two distinct prime divisors at every omitted site. Report two conventions: parity's report erasable (all 105 holes), and parity trusted (only the 47 odd holes). This extends the [ordinary guard-height audit](https://github.com/eliottcassidy2000/math/blob/6e4cf4a70892e883a6b071d5c3abcb9815624868/research/gilbreath-simultaneous-odd-unit-carrier-and-span116-guards.md) and the [span-156 one-erasure census](https://github.com/eliottcassidy2000/math/blob/a8395925b1b6d408752ca0e053a5bcf498d2a1ab/research/gilbreath-span156-one-erasure-exact-guard-count.md).

| Start | Guards, all | Guards, odd | Sharp height, all | Sharp height, odd | Optimal banks, all | Optimal banks, odd |
|---:|---:|---:|---:|---:|---:|---:|
| 16826490626111 | 64 | 48 | 8413245313103 | 1869610069577 | 1253826625536 | 44079842304 |
| 19095913054601 | 59 | 44 | 9547956527327 | 6365304351541 | 302330880 | 279936 |
| 23140858919561 | 63 | 45 | 11570429459807 | 7713619639883 | 3761479876608 | 3359232 |
| 27622862557001 | 64 | 48 | 9207620852359 | 9207620852359 | 10030613004288 | 27209779200 |
| 37731534065831 | 64 | 47 | 18865767032951 | 7546306813183 | 6449725440 | 995328 |
| 40155994030331 | 64 | 47 | 20077997015221 | 13385331343481 | 30958682112 | 45349632 |
| 41504695464041 | 62 | 47 | 20752347732047 | 680404843673 | 1354132755578880 | 1057916215296 |
| 42409612853081 | 61 | 45 | 21204806426597 | 14136537617723 | 78364164096 | 174680064 |
| 48366667156421 | 60 | 43 | 24183333578263 | 16122222385483 | 4403012567040 | 477757440 |
| 51859201762751 | 61 | 46 | 25929600881413 | 17286400587619 | 352638738432 | 90699264 |

The ordinary cheapest witness at 27,622,862,557,001 is no longer the best under erasure on any of these four metrics. The **fewest** guards are 59 at 19,095,913,054,601 when parity can be erased, or 43 at 48,366,667,156,421 when parity is free. The **smallest height** occurs at the earliest witness in the all-hole model, but at 41,504,695,464,041 in the odd-only model, where offset 12 factors as 61·680404843673. Rankings compare the ten known starts only, not unseen starts.

### Why minimum count and minimum height can be achieved together

The sharp height for one erasure is H=max over holes of their second-smallest distinct prime factor. If H is greater than the interval span, every factor exceeding H covers at most one hole, since it cannot divide any nonzero offset difference. In a minimum-count bank, any selected factor above H can be replaced by an unselected factor at most H dividing that same hole: at least two small factors exist there, and if both were already selected the large factor would be redundant. Repeating the replacement proves joint attainment. In these ten intervals the replay shows more: **all** count-optimal banks already fit under their sharp height. All witnesses have a two-factor hole, making two erasures impossible for either convention.

### Exact replay

First factor with sieved primes up to the square root of the largest endpoint. Force both factors of every two-factor hole; only primes shared among remaining deficits need a subset search. Each private factor can serve only its own row, so the independent binomial choices multiply. The exact count is a sum over the minimizing shared cores. The same calculation after clipping factors at the sharp height verifies the stronger all-optima statement.

```js
function solve(U){
 const F=new Set(U.filter(r=>r.f.length===2).flatMap(r=>r.f));if(U.some(r=>r.f.length<2))return null;
 const N=U.map(({x,f})=>({x,u:f.filter(p=>!F.has(p)),d:2-f.filter(p=>F.has(p)).length})).filter(r=>r.d>0);
 const I=new Map();for(let i=0;i<N.length;i++)for(const p of N[i].u){if(!I.has(p))I.set(p,[]);I.get(p).push(i);}
 const P=[...I.keys()].filter(p=>I.get(p).length>1);
 const q=N.map(r=>({d:r.d,u:r.u.filter(p=>I.get(p).length===1),mask:r.u.reduce((m,p)=>m|(P.includes(p)?1<<P.indexOf(p):0),0)}));
 const choose=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
 const pop=m=>{let n=0;while(m){m&=m-1;n++;}return n;};
 let best=999,count=0n,cores=0, repr=null;
 for(let S=0;S<1<<P.length;S++){
   let cost=pop(S),c=1n;
   for(const u of q){let d=Math.max(0,u.d-pop(S&u.mask));cost+=d;c*=choose(u.u.length,d);if(!c||cost>best)break;}
   if(!c||cost>best)continue;if(cost<best){best=cost;count=0n;cores=0;repr={S,bank:[...F,...P.filter((_,i)=>S>>i&1),...q.flatMap(u=>u.u.slice(0,Math.max(0,u.d-pop(S&u.mask))))]};}count+=c;cores++;
 }
 return {best:best+F.size,count:String(count),cores,F:F.size,remaining:N.length,shared:P.length,repr};
}
const W=[[16826490626111,64,48,8413245313103,1869610069577,"1253826625536","44079842304"],[19095913054601,59,44,9547956527327,6365304351541,"302330880","279936"],[23140858919561,63,45,11570429459807,7713619639883,"3761479876608","3359232"],[27622862557001,64,48,9207620852359,9207620852359,"10030613004288","27209779200"],[37731534065831,64,47,18865767032951,7546306813183,"6449725440","995328"],[40155994030331,64,47,20077997015221,13385331343481,"30958682112","45349632"],[41504695464041,62,47,20752347732047,680404843673,"1354132755578880","1057916215296"],[42409612853081,61,45,21204806426597,14136537617723,"78364164096","174680064"],[48366667156421,60,43,24183333578263,16122222385483,"4403012567040","477757440"],[51859201762751,61,46,25929600881413,17286400587619,"352638738432","90699264"]];
const lim=Math.ceil(Math.sqrt(W.at(-1)[0]+116)),B=new Uint8Array(lim+1),P=[];
for(let p=2;p<=lim;p++)if(!B[p]){P.push(p);for(let j=p*p;j<=lim;j+=p)B[j]=1;}
function factors(n){const a=[];for(const p of P){if(p*p>n)break;if(n%p===0){a.push(p);while(n%p===0)n/=p;}}if(n>1)a.push(n);return a;}
for(const row of W){
 const [n]=row,U=[];
 for(let x=0;x<=116;x++){const f=factors(n+x);if(f[0]!==n+x)U.push({x,f});}
 const O=U.filter(z=>z.x%2===0),h=Q=>Math.max(...Q.map(z=>z.f[1]));
 if(U.length!==105||O.length!==47||!O.some(z=>z.f.length===2))throw Error("tape");
 const HA=h(U),HO=h(O),A=solve(U),B=solve(O);
 const chk=(Q,H,S)=>{const T=solve(Q.map(z=>({...z,f:z.f.filter(p=>p<=H)})));return T.best===S.best&&T.count===S.count;};
 if([n,A.best,B.best,HA,HO,A.count,B.count].join()!==row.join()||!chk(U,HA,A)||!chk(O,HO,B))throw Error(n);
}
```
