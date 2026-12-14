# Smaller quadratic square-sum subdivision banks by separating the guards

**Every n-vertex graph, for n≥2, has an induced square-sum one-subdivision on positive labels below 65.44 n² (and below (16n−20)² by Bertrand alone).** A universal bank of hubs and one private label per possible edge suffices. This replaces the earlier [576 n² bound](https://github.com/eliottcassidy2000/math/blob/d005abae724c3244858b802db3173fd337977480/research/square_sum_one_subdivision_quadratic_prime_scale_20261214.md). The asymptotic coefficient with the least admissible prime is at most 64+o(1). The exponent two remains optimal by counting the vertices of a subdivided complete graph. This is not a bound for arbitrary frozen hub labels or for Erdős #151 itself.

## Put the hub guard in the same prime used to filter contacts

Take a prime p with 8n−10 < p < 16n−20 by [Bertrand's postulate](https://www.renyi.hu/~p_erdos/1932-01.pdf#page=1). Let r be a quadratic nonresidue modulo p and take 1≤r<p. Set a=2r. For 0≤i<j<n and d=j−i, use
```text
A_i = 8pi+a
B_ij = (p−2d)²−A_i = p²−4p(i+j)+4d²−a .
```
One-vertex graphs just use label 1.

**The two parts.** Hub sums reduce to 2a=4r, a nonsquare modulo p. Ports are odd, all congruent to 1−a modulo four because their designated roots p−2d are odd and the hubs share one residue modulo four. Port sums are therefore 2 modulo four, also impossible. Hubs are even, so the two families are disjoint. This separates the two guards: the [original construction](https://github.com/eliottcassidy2000/math/blob/d005abae724c3244858b802db3173fd337977480/research/square_sum_one_subdivision_quadratic_prime_scale_20261214.md) used the modulus-three port guard, necessitating a gap of 3d; the square class of the hub sum frees us to use 2d.

**Unique ports and contacts.** Equal ports give equal gap squares modulo p: their positive gaps are smaller than n and pairwise sums smaller than p, so the gaps agree, and then so do the sums of indices. If A_h+B_ij=s², then
```text
s² = p²+4p(2h−i−j)+4d²,  so s = ±2d mod p.
```
Here s is the nonnegative root. The inequality 2h−i−j≥−(2n−3) and the prime lower bound give s>2d. Also 4(2h−i−j)+8d=8h−12i+4j≤12(n−1)<3p, hence s<2p−2d. The only roots in this window are p−2d and p+2d, giving h=i and h=j exactly. Thus the [named-incidence atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/square-sum-availability-graceful-use-tiling-fibers.md) still retains a literal support matrix, not merely adjacency statistics.

**Height.** Since i+j≤2n−3 and p−4(i+j)≥3, every port is positive (a<2p). Every port is below p² because d²<p(i+j). Every hub is below (8n−6)p, which is below (16n−20)² for n≥2. The prime number theorem gives p=(8+o(1))n when using the first prime above the lower bound. At n=56 the least admissible prime is 439 and the replay uses 1,596 labels with maximum 193,166.

## Uniform height 65.44 n² from a finite prime-window check

The largest port occurs at (i,j)=(0,1): decreasing either index toward that pair increases the port, since the leading slope from p dominates the change of the gap square. It is at most p²−4p+2. The largest hub is at most (8n−6)p−2 because a≤2p−2. Put U(n)=max of those two expressions using the least prime above 8n−10. For 2≤n≤500001 a sieve verifies 25U(n)<1636n², with largest ratio 1846879/28224 at n=168, p=1361. This is a bound for this construction, not a lower bound on other possible labelings.

For n≥500002 use [Dusart, Proposition 6.8](https://arxiv.org/pdf/1002.0442#page=8) with x=8n−10>4,000,000. Since log x>10, there is a prime p≤x(1+1/2500). Hence p²<64.052n² and (8n−6)p<64.026n². This closes the numerical tail without checking large example graphs. The same short-interval formula gives the asymptotic quadratic coefficient 64.

## A fixed number of distinct parallel ports costs no extra exponent

For any fixed set C of positive odd centers choose M divisible by them all. For p>8Mn take hubs 8pMi+a and for each c in C use the port
```text
B_(i,j,c) = (cp − 2Md/c)² − A_i .
```
The prescribed roots are cp±2Md/c; the parity guard still works because c is odd and 2Md/c is even. For a contact candidate put δ=2Md/c. Its square is c²p²+4pM(2h−i−j)+δ². The interval ((c−1)p+δ,(c+1)p−δ) contains that root by p>8Mn and 0<δ<2Mn/c. Explicitly the lower margin after division by p is (2c−1)p+4M(2h−i−j)−2(c−1)δ, and the upper margin is (2c+1)p−4M(2h−i−j)−2(c+1)δ. For c=1 use the foregoing single-center bounds scaled by M; for c≥3 both are positive even with |2h−i−j|<2n and the displayed δ bound. Thus the only possible roots in that interval are the two named ones. Within a center the residue gap argument is unchanged (invert 2M/c modulo p). Distinct centers have disjoint port bands: (c²−1)p²−2p<B_(i,j,c)<c²p². Consequently any bounded-multiplicity loopless multigraph can choose private distinct ports for parallel edges while all labels stay O(n²) for fixed multiplicity. The simple-graph result above has the sharper explicit constant.

## Exact replay

```js

function prime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
function bank(n){
 if(n===1)return {p:0,offset:1,V:[[1,-1,-1]]};
 let p=8*n-9;while(!prime(p))p++;
 if(!(8*n-10<p&&p<16*n-20))throw Error('prime interval');
 const Q=new Uint8Array(p);for(let k=0;k<p;k++)Q[k*k%p]=1;
 let r=1;while(Q[r])r++;const offset=2*r;
 const V=Array.from({length:n},(_,i)=>[8*p*i+offset,-1,-1]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)V.push([(p-2*(j-i))**2-V[i][0],i,j]);
 return {p,offset,V};
}
let pairs=0,fixture;
for(let n of [...Array.from({length:36},(_,i)=>i+1),40,56,64]){
 const {p,offset,V}=bank(n),S=new Set();
 for(let j=0;j<V.length;j++){
  const [v,a,b]=V[j];if(v<=0||v>=(n===1?2:(16*n-20)**2)||S.has(v))throw Error('label bounds');
  S.add(v);
  for(let i=0;i<j;i++){
   const m=V[i][0]+v,z=Math.floor(Math.sqrt(m));
   if((z*z===m)!==(i===a||i===b))throw Error(JSON.stringify({n,p,i,j,m}));
   pairs++;
  }
 }
 if(n===56)fixture={p,offset,count:V.length,max:Math.max(...S)};
}

for(const n of [2,5,12]){
 const M=15,centers=[1,3,5],p0=8*M*n;let p=p0+1;while(!prime(p))p++;
 const Q=new Uint8Array(p);for(let z=0;z<p;z++)Q[z*z%p]=1;
 let r=1;while(Q[r])r++;
 const V=Array.from({length:n},(_,i)=>[8*p*M*i+2*r,-1,-1]),S=new Set();
 for(const c of centers)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
  V.push([(c*p-2*M*(j-i)/c)**2-V[i][0],i,j]);
 for(let j=0;j<V.length;j++){
  const [v,a,b]=V[j];if(v<=0||S.has(v))throw Error('multiplicity labels');S.add(v);
  for(let i=0;i<j;i++){
   const s=V[i][0]+v,t=Math.floor(Math.sqrt(s));
   if((t*t===s)!==(a===i||b===i))throw Error('parallel ports');
  }
 }
}
if(pairs!==5498031||JSON.stringify(fixture)!=='{"p":439,"offset":6,"count":1596,"max":193166}')
 throw Error('height replay');

const limit=500001,top=4010000,composite=new Uint8Array(top);
for(let a=2;a*a<top;a++)if(!composite[a])for(let j=a*a;j<top;j+=a)composite[j]=1;
let p=0, Ubest=1, nbest=1, pbest=0;
for(let n=2;n<=limit;n++){
 if(p<=8*n-10){p=8*n-9;while(p<top&&composite[p])p++;}
 if(p>=top)throw Error('sieve exhausted');
 const U=Math.max(p*p-4*p+2,(8*n-6)*p-2);
 if(25*U>=1636*n*n)throw Error(JSON.stringify({n,p,U}));
 if(BigInt(U)*BigInt(nbest)**2n>BigInt(Ubest)*BigInt(n)**2n){Ubest=U;nbest=n;pbest=p;}
}
if(Ubest!==1846879||nbest!==168||pbest!==1361)throw Error('prime-window maximum');

```
