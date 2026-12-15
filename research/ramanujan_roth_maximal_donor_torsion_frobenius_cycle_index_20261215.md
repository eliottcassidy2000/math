# Exact factorization census for maximal donor-linear Roth torsion

The [Jacobian annihilator and length test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a418e16ad159559bafcc5ff7062c9fa5ee832e4c/notes/roth-donor-linear-torsion-exact-jacobian-annihilator.md) says that for a squarefree form of degree 3≤d<p over F_p with neither named axis a root, the donor-linear length attains its upper bound exactly when Frobenius agrees on all geometric roots with one fractional-linear map. This has a complete cycle index, retaining both excluded axis marks. It concerns the first donor-graded graph, not terminal membership.

## Rationality and the twisted circle

The map M is unique because there are at least three distinct roots. The root set is stable under Frobenius, so raising its defining equality to p shows that the Frobenius of the map agrees again on the same set. Uniqueness gives M∈PGL₂(F_p) (normalize any nonzero entry to 1). For a given such M, the twisted projective equation
    
    Frob(t)=M(t)
    
has exactly p+1 distinct geometric solutions. Homogeneously it is the determinant of the Frobenius vector and the image under M, a nonzero form of degree p+1. In a finite chart where both sides are finite its dehomogenization is (ct+d)t^p−(at+b); its derivative is ct^p−a and cannot vanish at a root without forcing zero determinant. At infinity, use the reciprocal chart at both sides, where the same derivative test applies (a root at infinity requires M to fix infinity). The solution set is stable and Frobenius acts as M on it.

- The identity gives p+1 rational points; remove the named points 0,∞.
- Split semisimple M of order s>1, s|p−1, has its two rational fixed points in the set and (p−1)/s cycles of length s. Every nonidentity power below s has those same fixed points.
- Nonsplit semisimple M of order s>1, s|p+1, has no fixed points in the set, since neither eigenpoint is rational. It gives (p+1)/s cycles of length s.
- A nontrivial unipotent gives its one rational fixed point and one cycle of length p. It cannot contribute when 3≤d<p.

Thus in addition to completely split forms the only possible factorization types are **a linear factors plus b equal-degree s factors**, with a≤2 in split type and a=0 in nonsplit type. The degree condition is a+bs=d. For an irreducible form the upper length is attained for some form of degree d **iff d divides p−1 or p+1**. When it exists, there are precisely
    
    φ(d)·[ 1_{d|p−1}·binom(p+1,2)(p−1)/d
          +1_{d|p+1}·binom(p,2)(p+1)/d ]
    
monic irreducible examples. For instance at p=7,d=5 there are 192 extrema but none irreducible. At p=11,d=4 there are 2,250 extrema, including 330 irreducibles, all of nonsplit type.

## Two marked axes in the cycle index

Use variable z for degree. Add the following polynomials and take [z^d]; coefficients of degree <3 are not asserted because uniqueness is lost there.
    
    Identity: (1+z)^(p−1)
    
    For each s>1 dividing p−1:
      φ(s) (1+z^s)^((p−1)/s)
        × Σ_{j=0}^2 binom(2,j) binom(p−1,2−j) (1+z)^(2−j)
    
    For each s>1 dividing p+1:
      binom(p,2) φ(s) (1+z^s)^((p+1)/s).
    
Every split fixed pair with j named axes has exactly φ(s) order-s maps in its pointwise stabilizer, the cyclic split torus. Exactly 2−j fixed points can be chosen as roots. A nonsplit torus is specified by an unordered Galois conjugate pair of nonrational F_(p²)-points, of which there are binom(p,2); its pointwise stabilizer over F_p is F_(p²)^× / F_p^×, cyclic of order p+1. The axes can never occur on its twisted circle. Every chosen Frobenius-invariant subset of size d gives one squarefree monic polynomial; different M cannot duplicate it by uniqueness. The recurrence degeneracies of a vertical Smith profile and this Frobenius cycle type are separate invariants.

## Archive crosswalk and replay

The [quadratic Frobenius subset cycle index](https://github.com/eliottcassidy2000/math/commit/212d2e180f64adec27d0056e935c08eea88468c9) and [two-mark projective atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/11e1521168ce319d358bb25f40891f1e2adbaf2c) suggest counting invariant subsets only after removing the named marks. The [signed projective translation](https://github.com/eliottcassidy2000/translations/commit/fe72c6a11b0b19b79621d502ec1324bb2f0471d1) and [marked Smith translation](https://github.com/eliottcassidy2000/translations/commit/b32c3130a557327dc6950857843240f93c95b3c0) distinguish cycle counts from specific slot identifications. The [Roth target](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) still needs a bounded witness. [7](https://github.com/eliottcassidy2000/numerology/tree/main/7) and [11](https://github.com/eliottcassidy2000/numerology/tree/main/11) are number indexes, not equivalences.

Replay: exhaustive monic polynomial enumeration at (p,d)=(5,3–4),(7,3–5),(11,3–4), rank of 1,t,t^p,t^(p+1) in F_p[t]/(f), squarefreeness and irreducibility by polynomial gcd. The tuples are (p,d,extreme count,irreducible extreme count).
    
    (5,3,84,40), (5,4,88,30), (7,3,258,112), (7,4,522,84),
    (7,5,192,0), (11,3,1110,440), (11,4,2250,330).
    
```js
const C=(n,k)=>{if(k<0||k>n||k%1)return 0;let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a;};
const g=(a,b)=>b?g(b,a%b):a;
const phi=s=>Array.from({length:s},(_,i)=>i+1).filter(i=>g(s,i)===1).length;
function pred(p,d){
 let r=C(p-1,d);
 for(let s=2;s<=p+1;s++){
 if((p-1)%s===0)for(let j=0;j<=2;j++)for(let a=0;a<=2-j;a++)
 r+=phi(s)*C(2,j)*C(p-1,2-j)*C(2-j,a)*C((p-1)/s,(d-a)/s);
 if((p+1)%s===0)r+=C(p,2)*phi(s)*C((p+1)/s,d/s);
 }return r;
}
function brute(p,d){
 const mod=x=>(x%p+p)%p;let n=0,irr=0;
 const gcdDeg=(a,b)=>{
 a=a.slice();b=b.slice();const trim=x=>{while(x.length&&!x.at(-1))x.pop();};trim(a);trim(b);
 while(b.length){let z=1;while(mod(z*b.at(-1))!==1)z++;
 while(a.length>=b.length){const k=a.length-b.length,u=a.at(-1)*z;for(let j=0;j<b.length;j++)a[k+j]=mod(a[k+j]-u*b[j]);trim(a);}
 [a,b]=[b,a];}return a.length-1;};
 for(let i=0;i<p**d;i++){
 const f=Array.from({length:d},(_,j)=>Math.floor(i/p**j)%p);if(!f[0])continue;
 const one=Array.from({length:d},(_,i)=>+(i===0));
 const t=a=>a.map((_,j)=>mod((a[j-1]??0)-a[d-1]*f[j]));
 let tp=one;for(let j=0;j<p;j++)tp=t(tp);
 const r=[one,t(one),tp,t(tp)];let z=0;
 for(let j=0;j<d&&z<4;j++){const k=r.findIndex((v,i)=>i>=z&&v[j]);if(k<0)continue;
 [r[z],r[k]]=[r[k],r[z]];
 for(let i=z+1;i<4;i++){const a=r[z][j],b=r[i][j];for(let l=j;l<d;l++)r[i][l]=mod(a*r[i][l]-b*r[z][l]);}z++;}
 if(z!==3)continue;
 const ff=f.concat(1),der=ff.slice(1).map((a,j)=>mod(a*(j+1)));
 if(gcdDeg(ff,der)>0)continue;n++;
 function mult(a,b){let r=one.map(()=>0);for(const x of a){r=r.map((y,i)=>mod(y+x*b[i]));b=t(b);}return r;}
 let v=t(one),x=t(one),ok=true;
 for(let k=1;k<=Math.floor(d/2);k++){let u=Array.from({length:d},(_,i)=>+(i===0));for(let j=0;j<p;j++)u=mult(u,v);v=u;
 if(gcdDeg(ff,v.map((a,i)=>mod(a-x[i])))>0){ok=false;break;}}
 if(ok)irr++;
 }return [n,irr];}
const out=[];
for(const [p,k] of [[5,4],[7,5],[11,4]])for(let d=3;d<=k;d++){
 const r=brute(p,d),m=pred(p,d);
 const ir=phi(d)*((!( (p-1)%d )?C(p+1,2)*(p-1)/d:0)+(!( (p+1)%d )?C(p,2)*(p+1)/d:0));
 if(r[0]!==m||r[1]!==ir)throw Error([p,d,r,m,ir]);out.push([p,d,...r]);}
console.log(out);
```
