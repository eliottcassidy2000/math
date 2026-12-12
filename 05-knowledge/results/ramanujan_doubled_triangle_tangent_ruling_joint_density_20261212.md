# The tangent eighth-read gate remains independent after both ruling marks

The [two eighth-read fields](https://github.com/eliottcassidy2000/math/commit/b088007aaf44b0e84bad705a5945c28698c97e89) are disjoint over the rationals, but that does not by itself settle independence after adjoining the cube roots that control the pointwise ruling profiles. **The tangent gate remains independent even after conditioning on both ruling marks.** The missing test is a third cubic Kummer-class comparison, certified by three finite residue reductions.

Among pointwise eighth-read primes p=1 mod 12, the joint distribution is the product of these two rows of probabilities:

| Read | Outcome probabilities |
|--|--|
| Number of ruling marks that are cubes | zero: 4/9; one: 4/9; two: 1/9 |
| Tangent cubic and its square test | cubic nonsplit: 2/3; cubic split but square test fails: 1/4; tangent eighth read: 1/12 |

Thus among primes that admit **both** eighth reads, the largest pointwise deck-plane valuations are 4p+10 and 4p+12 in proportions 4/9 and 5/9, respectively. Their absolute densities among all primes are 4/20736 and 5/20736. This counts primes, not the number of marked tangent hyperplanes at an individual prime.

## Locate the only possible cubic intersection

Let F be the signed-root splitting field of y³+12y²−1152, the pointwise gate in the squared coordinates scaled by 9. Let T be the corresponding field for y³+12y²+768, the optimized tangent gate. Both cubics are irreducible mod 5 and have nonsquare discriminants of classes −21 and −1. Each cubic's three roots are independent squareclasses in its ordinary splitting field: at the split prime 101 for F and 41 for T, exactly one of the three residues is nonsquare. Conjugating this residue test forces each exponent in any putative square relation to vanish.

Hence both Galois groups are signed permutation groups C₂³⋊S₃. Their two quadratic characters come from the ordinary discriminant and the square root of the product of the cubic roots. For F these are −21 and 2; for T they are −1 and −3. The sets of nontrivial characters are disjoint. The groups are solvable with elementary two-dimensional abelianizations, so a nontrivial common quotient would force a common quadratic field. In particular F and T are linearly disjoint.

Put B=Q(i,√3) and X=FB. Then B is exactly the biquadratic field of T, X has degree 192, and Gal(XT/X) is the commutator group of the signed permutation group: even sign changes and even permutations, isomorphic to A₄. Its only possible nontrivial abelian quotient is its cubic quotient. Cardano makes that quotient explicit. Depressing the tangent cubic gives x³−48x+896, with Cardano radicands −448±256√3=−64(2∓√3)². Thus the cubic extension of X in XT is precisely X(cuberoot(2+√3)).

## Relate the two ruling marks and test the third class

Normalize a pointwise eighth direction to s=1, writing its three squared coordinates as the roots of 81x³+108x²−128. With t=2/√3, the two ruling parameters are z=(u₃+it)/(u₁+iu₂) and w=(u₃−it)/(u₁+iu₂). Put κ(z)=z(z⁴−1)/2. By the [ruling resolvent test](https://app.slack.com/archives/C0CR5PHT4LR/p1797071151190429), a mark that is a cube here has four rational directions, and a noncube has one (these marked lines already have the eighth-read point).

The symmetric ruling equation is 1+4zw(z²+w²)+6(zw)²+(zw)⁴=0. Put A=zw. It gives κ(z)κ(w)=−(A²−1)⁴/(64A), so the product has cubeclass −(A²−1)/A. Isotropy gives A=−(u₁−iu₂)/(u₁+iu₂). The quartic gate then gives the class of 4i/(u₁u₂u₃); the product u₁u₂u₃=±8√2/9 makes this the class of 9. Thus the two ruling marks together cut out E=X(cuberoot(κ(z)),cuberoot(3)).

It remains to exclude the cubic tangent intersection with E. Over X the three cubeclasses κ(z), 3, and 2+√3 have independent reductions: at the split primes below, express their cubic characters as exponents relative to the first nontrivial cube root of unity found by the replay.

| Prime | κ(z) | 3 | 2+√3 |
|--:|--:|--:|--:|
| 3049 | 1 | 0 | 0 |
| 15073 | 0 | 1 | 1 |
| 16657 | 0 | 0 | 2 |

The determinant is 2 modulo 3. Each row comes from a valid choice of prime of X over that rational prime, using the displayed signed-root and square-root reductions. A cube relation in X would reduce to a cube at each row, proving independence. Kummer theory yields Gal(E/X)=C₃². Since E∩XT can only be trivial or the cubic quotient just tested, it is X, and the joint Galois group over X is C₃²×A₄.

## From prime ideals to rational prime frequencies

[Chebotarev](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf) over X gives the product distribution. Taking rational primes split in X is equivalent to dropping higher-degree prime ideals, which have density zero, and dividing by the constant number 192 of degree-one primes above each split rational prime. The unordered ruling bucket and the tangent tests do not depend on the chosen prime above p, so no normality assertion about E over the rationals is needed in this step. The tangent cubic splits on the four elements in the normal Klein group of A₄, and the full tangent gate is the identity. The ruling characters form a uniform pair by the product relation. This gives the table and the absolute densities. The first known common example p=59833 has both ruling marks cubes, consistent with its one-ninth bucket, not a restriction on the other two buckets.

```js

function all(p){
 const m=x=>(x%p+p)%p, pow=(x,k)=>{let a=1;for(;k;k=Math.floor(k/2),x=m(x*x))if(k%2)a=m(a*x);return a};
 const root=new Int32Array(p);for(let i=1;i<p;i++)if(!root[m(i*i)])root[m(i*i)]=i;
 if(!root[p-1]||!root[3])return null;
 const rs=[];
 for(let i=1;i<p;i++)if(m(m(81*i+108)*m(i*i)-128)===0&&root[i])rs.push(i);
 if(rs.length!==3)return null;
 const [u,v,w]=rs.map(a=>root[a]), I=root[p-1],R=root[3],t=m(2*pow(R,p-2));
 const z=m(m(w+I*t)*pow(m(u+I*v),p-2));
 const K=m(m(z*m(pow(z,4)-1))*pow(2,p-2)), eps=(p-1)/3;
 let zeta=0;for(let g=2;g<p&&!zeta;g++){let r=pow(g,eps);if(r!==1)zeta=r;}
 let v3=[1,zeta,m(zeta*zeta)];return {p,rs,uvw:[u,v,w],I,R,z,K,chars:[K,3,m(2+R)].map(a=>pow(a,eps)), vec:[K,3,m(2+R)].map(a=>v3.indexOf(pow(a,eps)))};
}

const rows=[3049,15073,16657].map(all);
if(JSON.stringify(rows.map(r=>r.vec))!==JSON.stringify([[1,0,0],[0,1,1],[0,0,2]]))throw Error("Kummer matrix");
for(const [C,p,roots] of [[-1152,101,[47,51,92]],[768,41,[35,36,40]]]){
 const m=(x,p)=>(x%p+p)%p;
 const get=p=>Array.from({length:p},(_,x)=>x).filter(x=>m(x*x*(x+12)+C,p)===0);
 if(get(5).length||String(get(p))!==String(roots))throw Error("S3 certificate");
 const squares=new Set(Array.from({length:p},(_,x)=>x*x%p));
 if(roots.filter(x=>squares.has(x)).length!==2)throw Error("square independence");
}
console.log(rows,all(59833));
```
