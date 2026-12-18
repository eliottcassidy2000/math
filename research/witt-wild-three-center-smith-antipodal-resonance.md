# Wild three-center Hasse precision depends on an antipodal mark

The [tame jet-histogram theorem](https://github.com/eliottcassidy2000/math/blob/bd824b3ebf6bed21733e606653c5f2e592b09914/research/witt-many-center-tame-hasse-smith-by-jet-histogram.md) makes all normalized locations invisible at one common depth. This fails in the wild range even at **three** centers with identical pairwise valuations. In one family a single normalized sign test recovers the entire missing precision profile.

Let p be an odd prime, d≥1, and put the centers at 0, p^d u and p^d v, with u,v,u−v units in Z_p. Use consecutive Hasse packets of lengths (p−1,2,2) and a polynomial of degree less than p+3. Let z=1 when u+v=0 mod p and z=0 otherwise. The Smith exponents are p−1 zeros followed by
```
(p−2)d, (p−1)d+1, (p+1)d+z−1, (p+2)d−z.
```
At p=5 and d=1 the centers (0,5,10) and (0,5,20) give respectively (0,0,0,0,3,5,5,7) and (0,0,0,0,3,5,6,6). The pairwise distances agree exactly in Z_5 valuation, so even the entire unmarked residue tree and all packet lengths do not determine the losses. At p=3 the two nonzero residues must be opposite, so only z=1 is possible in this family.

## Proof by an exact four-column reduction

Put m=p−1. The center-zero reads give the first m coefficients by the identity matrix. Eliminate them integrally; the remaining four columns have degrees m,m+1,m+2,m+3. For u and v there is a value row and a first-derivative row. In any submatrix factor p^d per degree and charge back one p^d per derivative row: its determinant is p raised to d times (sum of column degrees minus number of derivative rows), multiplied by the normalized determinant at u,v.

- The first determinantal valuation is (m−1)d: use degree m in either derivative row.
- For size two, the lowest possible base exponent is (2m−1)d, from both derivative rows and degrees m,m+1. Its normalized determinant is m(m+1)u^(m−1)v^(m−1)(v−u), of valuation exactly 1. All other choices have base exponent at least 2md≥(2m−1)d+1, so the minimum is (2m−1)d+1.
- At size three, the lowest exponent is (3m+1)d, requiring degrees m,m+1,m+2, both derivative rows, and either value row. The normalized determinants are units times (m+2)v−mu and (m+2)u−mv, respectively. For instance the one with the u value row has determinant u^(2m)v^(m−1)(v−u)((m+2)v−mu). Both factors reduce to u+v mod p. Their difference is 2p(v−u), so their minimum valuation is exactly z, not higher even when the centers are much closer to exact opposition. Every other choice has base exponent at least (3m+2)d, no smaller than the attained (3m+1)d+z.
- The full determinant valuation is (4m+4)d. Indeed the confluent Vandermonde determinant for Hasse packets, in increasing packet order, is the product of each center difference to the product of its two packet lengths. One can see this by using the monic Newton basis with each center repeated according to its packet length: the jet read at a center vanishes on all later basis entries beyond its row, and the diagonal is the product of the preceding other-center differences. The center-zero identity contributes no valuation.

Taking successive differences gives the profile. The marked cross ratios are visible exactly because the column of degree p has a first derivative divisible by p; the following three-row minor tests opposition at the two other normalized centers. [The local reciprocal shortcut](https://github.com/eliottcassidy2000/math/blob/53f515782d0b5340119f6da34ace1978a887a402/research/riemann-witt-multicenter-hasse-worst-loss-local-reciprocals.md) predicts a possible cancellation of the worst loss; the calculation above determines both exponents affected by it and proves no deeper cancellation is possible in this family.

## Archive transfers

- The [residue-tree precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) motivates preserving normalized residues when a derivative layer loses its tame rank. The unmarked tree is explicitly held fixed here.
- [March tournament cumulant and path-homology synthesis](https://github.com/eliottcassidy2000/math/blob/18d2ece26c8762a7d0b4e2031d56dc3d69304a68/03-artifacts/drafts/S46e-synthesis-three-pillars.md) highlights forgotten odd-cycle information under coefficient aggregation. The analogue here is loss of a normalized center sum, not a correspondence between Smith exponents and tournament homology.
- [July Lonely Runner resonance decomposition](https://github.com/eliottcassidy2000/math/blob/80bab00db2072d099a46dff6d6ed0efd3e1678d0/04-computation/lrc_gmc2_resonance_unification_deathstar_S102.py) distinguishes true cancellation from similar individual amplitudes; it suggested testing a joint linear residue equation instead of comparing one pair distance.
- [October named prime-dilation Smith layers](https://github.com/eliottcassidy2000/math/blob/596f0d4397f13815d9c75d7d4996e3d7c6a989fd/05-knowledge/results/prime_dilation_response_20261030/README.md) separate compressed formulas from integral response structure. Here the same determinant valuation hides two different integral profiles. This does not glue the original Witt probes or give a mixed-characteristic global object.

## Replay

Exact p-adic unit elimination replays all 532 cases listed by the loop, with determinant check in each case.

```js
function vp(x,p){let v=0;if(!x)return Infinity;while(x%p===0n){x/=p;v++;}return v;}
function C(n,k){let h=1n;if(k>n)return 0n;for(let i=1;i<=k;i++)h=h*BigInt(n-i+1)/BigInt(i);return h;}
function inv(x,m){let a=x,b=m,u=1n,v=0n;while(b){const q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error("unit");return (u%m+m)%m;}
function smith(X,h,p1){
 const p=BigInt(p1), n=h.reduce((a,b)=>a+b,0),V=h.reduce((a,b,i)=>a+h.slice(i+1).reduce((c,d,j)=>c+b*d*vp(BigInt(X[i]-X[i+1+j]),p),0),0);
 const m=p**BigInt(V+1), mod=x=>(x%m+m)%m;
 const A=h.flatMap((z,i)=>Array.from({length:z},(_,j)=>Array.from({length:n},(_,d)=>d<j?0n:mod(C(d,j)*BigInt(X[i])**BigInt(d-j)))));
 const s=[];for(let i=0;i<n;i++){
  let best=Infinity,l=-1,k=-1;for(let r=i;r<n;r++)for(let c=i;c<n;c++){
   const z=vp(A[r][c],p);if(z<best){best=z;l=r;k=c;}}
  if(!Number.isFinite(best))throw Error("singular");
  [A[i],A[l]]=[A[l],A[i]];for(let j=i;j<n;j++)[A[j][i],A[j][k]]=[A[j][k],A[j][i]];
  const f=p**BigInt(best), w=inv(A[i][i]/f,m/f);
  for(let r=i+1;r<n;r++){
   const a=(A[r][i]/f*w)%(m/f);for(let c=i+1;c<n;c++)A[r][c]=mod(A[r][c]-a*A[i][c]);
  }
  s.push(best);
 }
 if(V!==s.reduce((a,b)=>a+b,0))throw Error("resultant");
 return s;
}
let checked=0;
for(const p of [3,5,7,11,13])for(let d=1;d<=4;d++)for(let u=1;u<p;u++)for(let v=u+1;v<p;v++){
 const X=[0,u*p**d,v*p**d], h=[p-1,2,2], z=Number((u+v)%p===0);
 const t=smith(X,h,p), want=[...Array(p-1).fill(0),(p-2)*d,(p-1)*d+1,(p+1)*d+z-1,(p+2)*d-z];
 if(String(t)!==String(want))throw Error(JSON.stringify({p,d,u,v,t,want}));checked++;
}
console.log(JSON.stringify({checked,p5:[smith([0,5,10],[4,2,2],5),smith([0,5,20],[4,2,2],5)]}));
```
