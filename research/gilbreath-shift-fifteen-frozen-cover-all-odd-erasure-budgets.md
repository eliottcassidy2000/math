# All odd-prime reserve budgets for one fixed shift-15 cover

For the [cap-109 shift-15 class with 100 one-fault guards](https://github.com/eliottcassidy2000/math/blob/f5fdb6146f472dc8e3c1774f5821338669f46f94/research/gilbreath-nine-gap-sharp-base-cover-with-100-odd-prime-reserves.md), the exact reserve law extends to **any** number r≥1 of lost distinct odd-prime buckets. Keep the original residues fixed. For an unmarked half-offset x let d_x be its number of base divisors. Then the exact number of extra buckets is
```
B(r)= Σ_x max(r+1−d_x,0) − 10.
```
The exact minimum largest new prime is the B(r)-th odd prime after 109. The base degree histogram is 110 positions of degree 1, 36 of degree 2, 12 of degree 3, and 3 of degree 4. Thus:
```
lost buckets         1      2      3      4      5
extra primes       100    246    404    565    726
largest prime      727   1777   3019   4349   5741
```
For r≥3 this is B(r)=161r−79.

The robust condition is exactly a total covering degree of r+1 at each position, since a certificate fails at a position iff every bucket protecting it is lost. Only ten available primes can hit two positions, and none can hit three: these are the primes in (109,170). Thus the total incidence deficit forces at least the stated count. Use the ten disjoint named pairs from the one-fault construction, each consisting entirely of degree-one base positions; they are useful for every r≥1. Give every remaining unit of deficit its own prime above 170. Those prime residues are legal, because they can only cover one half-offset and that offset is unmarked. This attains the bound using the first B(r) prime labels and proves the exact cap simultaneously. Parity is supplied separately and is not subject to these odd-bucket erasures. Neither the optimal choice of base cover nor existence of ten consecutive primes is claimed.

```js
const E=[0,15,32,54,77,92,125,140,155,170];
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109];
const R=[1,1,3,2,11,8,10,14,20,13,35,12,9,23,47,39,27,65,33,1,5,30,69,62,18,17,7,99];
const F=[[167,2,169],[163,5,168],[149,3,152],[151,9,160],[157,8,165],[137,12,149],[139,14,153],[131,4,135],[127,6,133],[113,18,131]];
const M=279734996817854936178276161872067809674997230n,S=74715654815580027375769095709218986909446513n;
const A=Array.from({length:169},(_,i)=>i+1).filter(x=>!E.includes(x));
const W=A.filter(x=>P.filter((p,j)=>x%p===R[j]).length===1);
const prime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,j)=>j+2).every(d=>n%d);
const Q=Array.from({length:727-109},(_,j)=>110+j).filter(prime);
if(M!==P.reduce((s,p)=>s*BigInt(p),2n)||S>=M||S%2n!==1n||
 !P.every((p,j)=>E.every(x=>x%p!==R[j])&&(S+2n*BigInt(R[j]))%BigInt(p)===0n)||
 A.length!==161||A.some(x=>!P.some((p,j)=>x%p===R[j]))||W.length!==110||Q.length!==100)
 throw Error("base witness");
const G=F.flatMap(([p,u,v])=>[u,v]);
if(new Set(G).size!==20||new Set(F.map(x=>x[0])).size!==10||Q.filter(p=>p<170).length!==10||
 !F.every(([p,u,v])=>Q.includes(p)&&v-u===p&&W.includes(u)&&W.includes(v)&&E.every(x=>x%p!==u%p)))
 throw Error("reserve pairs");
const singles=W.filter(x=>!G.includes(x)),big=Q.filter(p=>p>170);
if(singles.length!==90||big.length!==90)throw Error("singletons");

const d=A.map(x=>P.filter((p,j)=>x%p===R[j]).length);
if([1,2,3,4].map(t=>d.filter(x=>x===t).length).join()!=='110,36,12,3')throw Error('degrees');
const q=[];for(let p=110;q.length<726;p++)if(prime(p))q.push(p);
for(const [r,b,p] of [[1,100,727],[2,246,1777],[3,404,3019],[4,565,4349],[5,726,5741]]){
 const need=d.reduce((s,c)=>s+Math.max(r+1-c,0),0);
 if(need-10!==b||q[b-1]!==p)throw Error('reserve profile');
 const left=A.reduce((s,x,i)=>s+Math.max(r+1-d[i]-Number(G.includes(x)),0),0);
 if(left!==b-10)throw Error('incidence after pairs');
}
```
