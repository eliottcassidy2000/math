# Polynomial prime-wheel coupling in every degree: moment cutoff and sharp CRT assembly

Start with the [cubic rank-81 wheel](https://github.com/eliottcassidy2000/math/blob/31668691a6149d2d6b73008177ffd20474c85ec7/research/gilbreath_cubic_middle_prime_wheel_rank81_20261214.md) and the [marked two-hole filter](https://github.com/eliottcassidy2000/abstract-structures/blob/92bcf35676ce06c42e948df4f4d41697bb13e333/cards/marked-ray-escape/gilbreath-affine-two-hole-wheel.md). Exactly two middle holes can give a genuinely coupled test on two independent endpoint residues. With one hole, the endpoint exclusions factor; with three or more holes, two endpoints cannot fill them all. The two-hole mask is the all-ones matrix minus the two opposite ordered hole fillings; its rank is three over every field (use the two holes and any third residue).

## A moment bound for all degrees and every number of holes

Let f have degree at most D over F_p. For k≥1 with kD<p−1, Σ_x f(x)^k=0, by summing the monomials over the field. Compare the list f(x) to the list of all p residues. If its full image omits exactly h residues, the multiset of omitted points and the multiset of extra copies of image points both have size h and are disjoint. If hD<p−1, the first h power sums agree, so Newton's identities give equal elementary symmetric coefficients (all integers 1,…,h are units mod p). Their two monic polynomials are identical, an impossibility. Hence a positive full-image defect h always satisfies hD≥p−1. This proof uses multiplicities rather than counting pair collisions, and applies to any reduction of the integer polynomial.

Specialize to a middle of N consecutive parameter values and degree at most D. At p>2D+1, a nonpermutation has at least three missing residues even over the full field, and restricting to the packet does not help. If f permutes, the only way to have exactly two holes is N=p−2. For N≥2D+1, the small primes analyze the full image. Define the finite set
```
 S_D={odd p≤2D+1: some F_p polynomial of degree ≤D has exactly p−2 image values}.
```
Thus the joint wheel rank is at most 3^(|S_D|+1). This holds on complete endpoint residue grids; restricting grids cannot raise rank. Prime 2 is rank at most one for even offsets. At full-image primes the entire pattern is forbidden, so contributes rank zero rather than a hidden coupling.

## The upper bound is attained, uniformly in degree

For D≥3 choose a prime P≡2 mod3 with P−2≥2D+1, and set N=P−2. At every p in S_D choose one of the local witnesses. Since it has a collision, affinely reparameterize so that the colliding inputs are 0 and −P (distinct mod p), then subtract their common output. The resulting polynomial is divisible by X(X+P) mod p. Use constructive CRT to choose an integer polynomial G of degree ≤D−2 so that F(X)=2X(X+P)G(X) reduces to the chosen witness at each p in S_D. At P specify G=X/2 mod P, so F=X³ there. This is a permutation and its N-site prefix has the two required holes.

Every other odd prime q≠P automatically has the genuine collision F(0)=F(−P)=0 at two different residues. Thus **no untargeted prime can make the entire middle impossible**, even though those primes were not included in the CRT. Choose the coefficients of G nonnegative in their CRT classes, so F gives strictly increasing even offsets for X≥0. Its degree can be made exactly D by adding an appropriate CRT modulus multiple to the highest coefficient if needed. Tensoring the nonzero local masks gives precisely rank 3^(|S_D|+1), over every field. This gives the exact maximal rank over polynomial middles of degree ≤D and lengths N≥2D+1, in terms of a finite field palette. It does not give a prime realization or an arbitrary-length estimate on observed prime blocks.

In degrees 3 and 4 the maximum is 81. In degree 5 the palette adds 11 (take X^5+X^3 there), giving **243**. In degrees 6 and 7 it adds 13 (take X^6+2X^4+2X^3+X² there), giving **729**. The small cases are witnessed at 3 by a constant, at 5 by X², and at 7 by X³+X. The moment cutoff shows there are no other small primes in these degrees. In degree 2 the value is 27: use F(X)=6(PX²+X) for a prime P>7 and N=P−2; all other primes greater than 3 either see a nonpermutation quadratic or are the two-hole prime 5.

## Direct CRT replay

The tables use P=17 and N=15, with no prime-pattern search.

~~~js
const loc={"3":[0],"5":[0,0,1],"7":[0,1,0,1],"11":[0,0,0,1,0,1],"13":[0,0,1,2,2,0,1]};
const mod=(x,p)=>(x%p+p)%p;
function val(a,x,p){let v=0;for(let i=a.length-1;i>=0;i--)v=mod(v*x+a[i],p);return v;}
function prime(x){if(x<2)return false;for(let t=2;t*t<=x;t++)if(x%t===0)return false;return true;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const [p0,a] of Object.entries(loc)){const p=Number(p0);if(new Set(Array.from({length:p},(_,x)=>val(a,x,p))).size!==p-2)throw Error("local "+p);}
function construction(d,P){
 if(!prime(P)||P%3!==2||P-2<2*d+1)throw Error("bad P");
 const ps=Object.keys(loc).map(Number).filter(p=>loc[p].length-1<=d), Q=ps.reduce((x,p)=>x*p,P);
 const target=new Map([[P,[0,Math.floor(P/2)+1]]]);
 for(const p of ps){
  let pair=null;
  for(let i=0;i<p&&!pair;i++)for(let j=i+1;j<p&&!pair;j++)if(val(loc[p],i,p)===val(loc[p],j,p))pair=[i,j];
  const [u,v]=pair,alpha=Array.from({length:p},(_,i)=>i).find(i=>mod(i*P+v-u,p)===0);
  // Interpolate coefficients of the transformed local polynomial via affine composition.
  let poly=[0];for(let i=loc[p].length-1;i>=0;i--){
   const next=Array(poly.length+1).fill(0);
   poly.forEach((z,j)=>{next[j]=mod(next[j]+u*z,p);next[j+1]=mod(next[j+1]+alpha*z,p);});
   next[0]=mod(next[0]+loc[p][i],p);poly=next;}
  poly[0]=0;
  const g=Array(d-1).fill(0),inv2=(p+1)>>1;
  for(let j=d;j>=2;j--){g[j-2]=mod((poly[j]??0)*inv2,p);poly[j-1]=mod((poly[j-1]??0)-2*P*g[j-2],p);}
  if(poly[1])throw Error("division");
  target.set(p,g);
 }
 const g=Array(d-1).fill(0);
 for(const [p,a] of target){
  const m=Q/p,i0=Array.from({length:p},(_,i)=>i).find(i=>m*i%p===1);
  for(let i=0;i<g.length;i++)g[i]=mod(g[i]+m*i0*(a[i]??0),Q);
 }
 const N=P-2, found=[];
 for(let p=3;p<=P;p++)if(prime(p)){
  const s=new Set;for(let x=0;x<N;x++)s.add(mod(2*x*(x+P)*val(g,x,p),p));
  if(s.size===p)throw Error("middle not admissible");
  if(s.size===p-2)found.push(p);
 }
 if(String(found)!==String([...ps,P]))throw Error("wrong local ranks "+[d,P,found]);
 return {d,P,g,rank:3**found.length};
}
console.log(construction(5,17),construction(6,17),construction(7,17));

~~~
