# Four odd clock primes: 520 genuine sites, or 576 with squarefree lengths

Limit the common prime alphabet of two clocks to at most four odd primes, and require that their cycles have odd length at least three. The smallest nonisomorphic pair invisible to all single-prime Smith probes at every operator power has **520 sites**, unique up to exchange. If every cycle length must also be squarefree, the sharp minimum is **576**, again unique.

This fills the slot between the [all-odd 460-site optimum](https://github.com/eliottcassidy2000/math/commit/0180add9648c223ef22aa184ec5022e49d2e7acd), which uses five primes, and the [1660-site three-prime optimum](https://github.com/eliottcassidy2000/math/commit/05cf9d82bffabe5a8852081f1dcf0cd8765e40d8). With three distinct odd primes and squarefree lengths there is **no** such pair of any size: there is only one possible three-support corner packet and it cannot balance its singleton coefficient.

## The 520 pair: a 5-to-17 exchange on a 21 spine

Writing Q_m for the usual three-factor corner packet, the difference is Q_315−Q_357:
```
A = (5,9,21,51,119,315)
B = (3,17,35,45,63,357).
```
The packet charges balance because **(9−1)(5−1)=(3−1)(17−1)=32**, with 7 fixed. The top lengths are 21·15 and 21·17, separated by 42. More structurally, strip the 7 factor and the remaining signed packet has positive and negative state mass **65**:
```
M = +[45]+[3]+[17]−[9]−[5]−[51].
```
For *every* odd prime s outside {3,5,17}, multiply M by X_s−1. The resulting two physical odd clocks each have **65(s+1)** states, six cycles, and no singleton. The smallest pinned s is 7, giving 520. The first mixed probe is d=15: rational ranks still agree, but the square-probe s-primary torsion order changes by a factor s^8, with no other primary difference. This follows directly from the two-prime marginal test: Q_(45s) contributes +8 in its s valuation column after the 3- and 5-conditions, and Q_(51s) vanishes because 17 was left unread. Thus one fixed construction supplies infinitely many genuine four-prime pairs, each with the same first mixed detector.

The clock-edit and matrix-rank distances are exactly 10 and 8 throughout this family. The two aggregate bundles are the 65 block and the 65s block. Since there are twelve cycles in total, all odd and unmatched, three bundles would need four cycles in each. Four-cycle balance is linear in s; the only eligible s allowing any are 7,13,19, with respectively 1,2,1 possible four-cycle bundles. No three-bundle partition is possible.

The numerical bridge to Fermat primes has a clean scope. The factor exchange Q_(p² q s)−Q_(p r s) works precisely when r−1=(p+1)(q−1). At p=3 this sends q=2^k+1 to r=2^(k+2)+1. Both are Fermat-number shaped only at k=2, because two powers of 2 differ by 2 only for 2 and 4. Thus 5→17 is forced **in this particular exchange**, not evidence that no further Fermat primes exist.

## The 576 squarefree pair

The squarefree minimum is Q_273+Q_105−2Q_195 on {3,5,7,13}:
```
A = (7,7,15,39,65,65,105,273)
B = (5,13,21,21,35,91,195,195).
```
Its charges are 144+48−2·96. The same relation balances the number of packets, cancelling the singleton. This is 24² sites; the squarefree restriction costs 56 states above the 520 minimum. The first mixed probe is again d=15 and the square-probe A/B torsion ratio is 7^8/13^16. One way to see how it uses the same arithmetic as the earlier 336-site fixed-point example: its balance uses the same three distinct charge values but needs a finite difference across all three to erase the singleton, not just the 1:2 relation.

## Exhaustive proof of the two minima

In either range, four different odd prime divisors cannot occur in one length (the minimum is 1155). By the two-prime marginal equivalence for single-prime Smith probes, the signed difference therefore has a unique expansion in three-support packets, and the coefficient of Q_m is exactly the signed multiplicity of its top length m. After cancelling common cycles, the positive and negative top coefficients each have state budget at most N. Having no fixed sites says the two sides use equal numbers of packets. Equality of state sums says their summed charges agree. So enumerate multisets of positive top packets with budget N, and join on both the packet count and the summed corner charge, finally requiring the joint prime alphabet to have at most four elements.

At N=520 there are 18 candidate top lengths, 59 allowed one-sided multisets, and only four disjoint matched pairs before expansion. Their full masses are 576,675,680,520 respectively. At N=576 with squarefree top lengths there are likewise 18 eligible lengths, 75 one-sided multisets and just one matched pair. Expanding its corners verifies 576 and both physical cycle lists. These are finite proofs of the minima, not proposals based on a sample.
```js

function fact(n){let f=[];for(let p=3;p<=n;p+=2)if(n%p===0){let q=1;while(n%p===0){n/=p;q*=p;}f.push([p,q]);}return f;}
function census(N,C,sq=false){
 const Q=Array.from({length:(N+1)>>1},(_,i)=>i*2+1).map(n=>[n,fact(n)]).filter(([n,f])=>f.length===3&&(!sq||f.every(([p,q])=>p===q)));
 const primes=[...new Set(Q.flatMap(([n,f])=>f.map(t=>t[0])))].sort((a,b)=>a-b);
 const A=Q.map(([n,f])=>({n,f:f.map(t=>t[1]),w:f.reduce((a,t)=>a*(t[1]-1),1),m:f.reduce((a,t)=>a|(1n<<BigInt(primes.indexOf(t[0]))),0n)}));
 const pc=x=>x.toString(2).replaceAll("0","").length, bank=new Map(),P=[];
 let sols=[],mass=N,match=0,inventory=[];
 function gen(i,b,s,w){
  if(P.length){
   const k=P.length+","+w;
   let R=bank.get(k);if(!R){R=[];bank.set(k,R);}
   R.push([P.slice(),s,N-b]);
  }
  for(let j=i;j<A.length&&A[j].n<=b;j++){const q=A[j],m=s|q.m;if(pc(m)>C)continue;P.push(j);gen(j,b-q.n,m,w+q.w);P.pop();}
 }
 gen(0,N,0n,0);
 const exp=i=>{
  const f=A[i].f, B=[];
  for(let m=0;m<8;m++){let d=1,z=-1;for(let b=0;b<3;b++)if(m>>b&1){d*=f[b];z*=-1;}B.push([d,z]);}
  return B;
 };
 const E=A.map((_,i)=>exp(i));
 for(const R of bank.values())for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++){
  const [P,U,bp]=R[i],[Q,V,bq]=R[j];if(P.some(x=>Q.includes(x))||pc(U|V)>C)continue;match++;
  const a=Array(N+1).fill(0);for(const v of P)for(const [k,z] of E[v])a[k]+=z;for(const v of Q)for(const [k,z] of E[v])a[k]-=z;
  let y=a.reduce((s,x,i)=>s+i*Math.max(0,x),0);
  inventory.push([P.map(i=>A[i].n),Q.map(i=>A[i].n),y]);if(y<mass){mass=y;sols=[];}
  if(y===mass)sols.push([P.map(i=>A[i].n),Q.map(i=>A[i].n),a.flatMap((v,i)=>v>0?Array(v).fill(i):[]),a.flatMap((v,i)=>v<0?Array(-v).fill(i):[])]);
 }
 return {N,C,n:A.length,match,t:[...bank.values()].reduce((s,v)=>s+v.length,0),mass,sols,inventory};
}
const A1=census(520,4),A2=census(576,4,true);
if(A1.n!==18||A1.t!==59||A1.match!==4||A1.mass!==520||A1.sols.length!==1||
 A2.n!==18||A2.t!==75||A2.match!==1||A2.mass!==576||A2.sols.length!==1)throw Error("minimality");
if(A1.sols[0][2].join()!=="5,9,21,51,119,315"||A1.sols[0][3].join()!=="3,17,35,45,63,357"||
 A2.sols[0][2].join()!=="7,7,15,39,65,65,105,273"||A2.sols[0][3].join()!=="5,13,21,21,35,91,195,195")throw Error("extremizers");
{
const A=[[45,0],[3,0],[17,0],[0,9],[0,5],[0,51]],B=[[9,0],[5,0],[51,0],[0,45],[0,3],[0,17]],h={};
const pc=i=>i.toString(2).replaceAll("0","").length, f=(L,m,j)=>L.reduce((s,x,i)=>s+((m>>i&1)?x[j]:0),0);
const prime=n=>n>1&&!Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).some(d=>n%d===0);
for(let x=1;x<64;x++)for(let y=1;y<64;y++)if(pc(x)+pc(y)===4){
 let m=f(A,x,0)-f(B,y,0),b=f(B,y,1)-f(A,x,1);
 if(!m&&!b)(h.inf??=[]).push([x,y]);else if(m&&b%m===0&&prime(b/m)&&![2,3,5,17].includes(b/m))(h[b/m]??=[]).push([x,y]);
}
if(JSON.stringify(h)!=='{"7":[[26,2]],"13":[[10,24],[56,2]],"19":[[18,40]]}')throw Error('bundle census');}
```
