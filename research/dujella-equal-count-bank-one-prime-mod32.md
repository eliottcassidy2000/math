# One prime repairs the equal-count Dujella bank through 32

The [graded bank replay](https://github.com/eliottcassidy2000/math/blob/b1b9eb242604259fdbe4357f010639464f41d827/research/dujella-marked-place-bank-higher-power-lift-and-graded-repair.md) gives a two-prime addition 67 and 71 and leaves minimality open. A single good odd prime suffices: **134177**, with **134144** points. This is the least single good odd prime for this bank.

At the fifth layer the old blind space is {0,2,5,7} in the three free marked directions. To inject it with one new place, the local quotient 16G/32G needs dimension two. Both elementary divisors in the local 2-primary group must therefore be at least 32, so 1024 divides the order and full E[32] is rational at the new place. Nondegeneracy of the Weil pairing forces p ≡ 1 mod 32. Hasse excludes p< 993 in this residue class (or check all such primes directly). Filter the remaining primes by these necessary conditions, then apply the actual graded tests. At 134177 the intersections of the local blind spaces at layers 1–5 are all {0}; layer six is not repaired. One prime is minimal because the unaugmented bank fails at layer three. The finite least-prime conclusion is restricted to good odd primes as stated.

In parallel the cap-three gate-cover observation yields a deterministic Gilbreath organizing bound: if the seed parity has r switches, the number of mixed gates in the next 2^m layers is at most r·3^m. The switch tape in row j is the jth Pascal fold of the initial switch tape; use its stencil size 2^popcount(j) and sum. This restricts the branch ledger on sparse-switch model seeds, not the integer-height cap or infinite prime wall.

## Replay
~~~js

const root=[-18326158656,9384104640,8942054015];
const xx=[8752256120,-11262980160,14573045640,-4944920640,root[0]];
const yy=[-569942016468520,-1716543211675680,-981675758596400,1639815069851040,0];
const h0=[[2188064030n,-7124272297330n],[-2815745040n,-214568724545880n],[3643261410n,-122557804465830n],[-1236230160n,203972501847720n]].map(([x,y])=>Number(8n*y+4n*x));
function G(p){const m=x=>(x%p+p)%p;const rootp=root.map(m),A2=m(-rootp.reduce((u,v)=>u+v)),A4=m(rootp[0]*rootp[1]+rootp[0]*rootp[2]+rootp[1]*rootp[2]);const f=x=>rootp.reduce((u,r)=>m(u*(x-r)),1);
const inverses=[0];inverses[1]=1;for(let i=2;i<p;i++)inverses[i]=m(-Math.floor(p/i)*inverses[p%i]);
function add(P,Q){if(!P)return Q;if(!Q)return P;const [x,y]=P,[z,t]=Q;if(x===z&&m(t+y)===0)return null;let s=x===z?m((3*x*x+2*A2*x+A4)*inverses[m(2*y)]):m((t-y)*inverses[m(z-x)]);const a=m(s*s-A2-x-z);return [a,m(s*(x-a)-y)];}
const pts=[null],sq=Array.from({length:p},()=>[]);for(let j=0;j<p;j++)sq[m(j*j)].push(j);for(let i=0;i<p;i++)for(let j of sq[f(i)])pts.push([i,j]);const ref=xx.map((x,i)=>[m(x),m(i===4?0:h0[i])]);
const Q=Array.from({length:32},(_,mask)=>ref.reduce((acc,P,i)=>mask&(1<<i)?add(acc,P):acc,null));
const dbl=(u,k)=>{for(let j=0;j<k;j++)u=add(u,u);return u};
function blind(k){const S=new Set(pts.map(x=>JSON.stringify(dbl(x,k))));return Q.reduce((a,P,i)=>S.has(JSON.stringify(dbl(P,k-1)))?a|(1n<<BigInt(i)):a,0n);}
return {p,n:pts.length,blind,exponent:(()=>{for(let i=0;i<8;i++)if(pts.every(P=>dbl(P,i)===null))return i;return null})()};}
const par=x=>{let n=0;while(x){n^=1;x&=x-1;}return n;};
function dyad(k){let S=0n;
for(let m=0;m<32;m++){if(k===2||k===3){if(m&16)continue;}if(k>=4&&m&24)continue;
const rows=(k===1?[5,17,10]:k<=3?[5,10]:[5]); // forms annihilating T2, or both T2 and T8
if(rows.every(r=>!par(m&r)))S|=1n<<BigInt(m);}
return S;
}
function scan(Gs,use2,k){const dim=k===1?5:k<=3?4:3;let z=use2?dyad(k):(1n<<BigInt(1<<dim))-1n;
for(const g of Gs)z&=g.blind(k);
return Array.from({length:1<<dim},(_,x)=>x).filter(x=>z&(1n<<BigInt(x)));
}


const base=[53,59,73].map(G),tested=[];
for(let p=33;p<=134177;p+=32){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0)||new Set(root.map(x=>(x%p+p)%p)).size<3)continue;
 const A=root.map(x=>(x%p+p)%p), Q=new Uint8Array(p);for(let x=1;x<p;x++)Q[x*x%p]=1;
 let n=1;for(let x=0;x<p;x++){let a=A.reduce((r,y)=>(r*(x-y)%p+p)%p,1);n+=a?2*Q[a]:1;}
 if(n%1024)continue;
 const T=G(p); if(T.n!==n)throw Error("count");
 const K=[1,2,3,4,5].map(k=>scan([...base,T],false,k));tested.push([p,n,K[4]]);
 if(K.every(s=>s.length===1)){if(p!==134177||n!==134144||tested.length!==31)throw Error("minimum");console.log({tested,K,next:scan([...base,T],false,6)});break;}
}
~~~
