# A square-sum bank of height (6.253 + o(1))r² for subdivided stars

The center can still be fixed at 2. The [one-repair construction](https://github.com/eliottcassidy2000/math/blob/b5edcf9fb5b3b16ad2c076fc455d64b4f17732a5/research/square_sum_subdivided_star_odd_gap_crt_20261214.md) reaches coefficient 7.238134. A finite menu raises the acceptance rate of the optional lower band to over 99.8568%, lowering the coefficient to **6.252983** (rounded upward to 6.253). This is not an optimality claim.

Use all odd high indices t with (M−4)/3<t≤M and t≥3. Try every odd low index v with M/5≤v≤(M−4)/3 and v≥3. The port is B_t=t²−2 and its leaf is A_t=q(2t+q)+2. Normally q=1. For each retained low v, repair the unique high index t=3v+4 by using the first passing q in (3,5,9,11,17,23,27,29,41,81). A gap passes if no prime p with 5≤p<5q, p≠q, divides 6v+8+q. Repair targets are injective and no other gap-one leaf can hit that low port: g≥5 would require an index at least 5v+12>M. For a high port, g≥3 already exceeds M in the gap-one equation. Intended g=1 contacts are unique.

Here is why a repaired leaf cannot touch the wrong port. A square contact corresponds to a positive odd g with q(2t+q)=g(2w+g) for a port index w≥M/5 and w≤M. For g≥5q the right side is at least 2qM+25q², above 2qM+q². If g≤q/3, the implied w>3t>M because t≥3M/5+4. When q is a power of 3, 2t+q=6v+8+q is not divisible by 3. If g is a pure power of 3 the valuation forces g=q; otherwise a prime p≥5 below 5q divides g and is excluded by the guard. When q is a prime congruent to 5 mod 6, again 3 cannot divide g. Either g has a prime factor other than q (excluded), or the size restriction forces g=q. The intended port w=t is then unique.

Ports are 3 mod 4; leaves are 1 mod 4; the only center–port contacts are the intended ones, while center–leaf and within-family sums cannot be squares. Each fixed-q leaf label increases strictly with t. Different powers of three give distinct 3-adic valuations of A_t−2. A prime-gap leaf has A_t−2 coprime to 3; two distinct prime-gap families cannot collide because the larger gap guards against the smaller prime. The repaired leaves are all larger than the gap-one leaves. Thus the graph is induced with no repeated labels.

With Q fixed, the allowed low indices have CRT density D₀ among odd indices, since all guard primes are odd. The upper band supplies M/3+O(1) ports, and the lower band D₀M/15+O(1). Inclusion-exclusion over the ten gap choices computes D₀ exactly by counting the union of simultaneous CRT tests; it yields 0.9985686964…. The largest port is at most M²−2 and the leaves are O(M), so choosing M=r/(1/3+D₀/15)+O(1) proves the bound. Within this two-band design the ideal coefficient if every lower ray passed would be 25/4, not a lower bound for the square-sum graph itself.

```js
const qs=[3,5,9,11,17,23,27,29,41,81];
const isPrime=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>=2};
const P=[];for(let p=5;p<5*Math.max(...qs);p+=2)if(isPrime(p))P.push(p);
const G=qs.map(q=>P.filter(p=>p<5*q&&p!==q).map(p=>[p,Array.from({length:p},(_,v)=>v).find(v=>(6*v+8+q)%p===0)]));
const J=G.map(a=>new Map(a));
let N=0n,D=P.reduce((x,p)=>x*BigInt(p),1n);
for(let m=1;m<(1<<qs.length);m++){
 let v=1n,t=0;for(let i=0;i<qs.length;i++)t+=m>>i&1;
 for(const p of P){const B=new Set();for(let i=0;i<qs.length;i++)if((m>>i&1)&&J[i].has(p))B.add(J[i].get(p));v*=BigInt(p-B.size);}
 N+=t%2?v:-v;
}
if(N*1000000n<=998568n*D)throw Error("density");
if(1000n*(15n*D)**2n>=6253n*(5n*D+N)**2n)throw Error("constant");
function bank(M){
 const low=new Map(), special=new Map();
 for(let v=3;3*v+4<=M;v+=2)if(5*v>=M){
   const i=G.findIndex(row=>row.every(([p,r])=>v%p!==r));
   if(i>=0){low.set(v,1);special.set(3*v+4,qs[i]);}
 }
 for(let t=3;t<=M;t+=2)if(3*t+4>M)low.set(t,special.get(t)??1);
 const V=[[2,-1]];
 for(const [t,q] of low){const j=V.length;V.push([t*t-2,0],[2*q*t+q*q+2,j]);}
 return V;
}
let checked=0,fixture=[];
for(const M of [...Array.from({length:120},(_,i)=>i+1),501,1001,2001]){
 const V=bank(M), S=new Set();
 for(let i=0;i<V.length;i++){
   const [a,j0]=V[i];if(a<=0||S.has(a))throw Error("repeated label");S.add(a);
   for(let j=0;j<i;j++){const x=a+V[j][0], t=Math.floor(Math.sqrt(x));if((t*t===x)!==(j===j0))throw Error([M,i,j,x]);checked++;}
 }
 if(M===2001)fixture=[(V.length-1)/2,Math.max(...S)];
}
console.log({checked,fixture,N:String(N),D:String(D)});

```
