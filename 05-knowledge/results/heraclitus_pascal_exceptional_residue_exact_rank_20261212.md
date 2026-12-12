# The carry algebra at each exceptional Pascal residue

**Proved.** The [normalized Pascal determinant](https://github.com/eliottcassidy2000/math/commit/60e9ee0241a4c2fead024e027d9281a5308b8a72) detects a rank loss at every c∈F_p from dilation depth d≥2. The actual rank at those residues is constant in depth:

| Characteristic and residue | Rank for every d≥2 |
|---|---:|
| p=2, either residue | 3 |
| p odd, c=0 or −1 | p+1 |
| p odd, c≠0,−1 | (p+3)/2 |

In fact the surviving read algebra has basis 1,C,...,C^(r−1),D, where r is the indicated rank minus one, and relations C^r=D²=CD=0. The matrix has p^d columns, so a large exceptional corank is not merely one relation with high multiplicity. At d=1 there is no D: the rank is p at 0 and −1 and (p+1)/2 at the other residues for odd p, and it is 2 in characteristic two.

## Specialize in a thickened coordinate

Use the stage generators R_b from the determinant proof, b=0,...,d−1, whose powers with digit exponents give the columns of the normalized carry matrix. At Z=c∈F_p specialize the coordinate algebra to F_p[x]/(x^(p^d)−c)=F_p[z]/z^(p^d), where z=x−c. Set U=x^(p^(d−b−1)), V=U^p at stage b. Then U=c+v with v=z^(p^(d−b−1)), and any stage expression can be reduced modulo v^(p^(b+1)). Multiplication by nonzero scalars in the stage formulas does not change any result below.

For odd p, write L for the finite logarithm. The stage b reads L(U)(V^p−V)^t, with t=(p^(2b)−1)/(p+1). Since V^p−V=v^(p²)−v^p has v-order p, every stage b≥2 is zero: t≥p^b for those b. At b=1 the stage reduces, up to sign, to

    D = v^(p(p−1)) L(c+v)   mod v^(p²).

All p terms of the shifted finite logarithm fit below the cutoff. It is nonconstant, so D is not in the subalgebra of polynomials in v^p, i.e. the algebra where all powers of R_0 live. Also D²=0 and multiplication by any centered first-stage factor kills D: a centered first-stage factor already has order at least v^p when written on this second-stage scale.

At b=0 the stage is L(c+v) modulo v^p. Center it by subtracting L(c) and call the result C. Its v-order is 1 at c=0,−1 and 2 elsewhere: L'=(1−U^(p−1))/(1+U) has the simple roots F_p minus {0,−1}. Distinct nonzero powers of C have distinct initial degrees. Thus C generates an algebra of dimension p or (p+1)/2, respectively. Coupling it to the independent D gives precisely the stated rank and presentation.

For p=2 the first stage is U, centered to z^(2^(d−1)). At b≥2 the factor (V²+V)^((4^b−4)/3) alone vanishes, by 2(4^b−4)/3≥2^(b+1). At b=1 the stage is U^6+U^5+U³+U², which at U=c+v is v²+v³ modulo v⁴ for either c. Hence on the second-stage scale C=v² and D=v²+v³, so 1,C,D are independent and all products between C,D are zero. These exhaust the allowed digit products, completing the calculation.

## Exact small replay

The code constructs the normalized stage reductions in the local coordinate, specializes all exceptional residues, and ranks the resulting digit-product columns. It tests depths up to four at 2 and three at 3, 5, and 7.

```js
const mod=(x,p)=>(x%p+p)%p;
for(const p of [2,3,5,7])for(let d=1;d<=(p===2?4:3);d++)for(let c=0;c<p;c++){
 const q=p**d;
 function add(a,b,k=1){const r=new Map(a);for(const [i,y] of b){const v=mod((r.get(i)||0)+k*y,p);if(v)r.set(i,v);else r.delete(i)}return r;}
 function mul(a,b){const r=new Map();for(const [i,x] of a)for(const [j,y] of b)if(i+j<q){const v=mod((r.get(i+j)||0)+x*y,p);if(v)r.set(i+j,v);else r.delete(i+j)}return r;}
 const one=new Map([[0,1]]);
 function pow(a,n){let r=one;while(n){if(n%2)r=mul(r,a);a=mul(a,a);n=Math.floor(n/2)}return r;}
 let cols=[one];
 for(let b=0;b<d;b++){
  const U=add(new Map([[p**(d-b-1),1]]),one,c), V=pow(U,p), G=add(pow(V,p),V,-1);
  let R=new Map();
  if(p===2){
   if(!b)R=U;
   else{
    for(const i of [6,5,3,2])R=add(R,pow(U,i));
    R=mul(R,pow(G,(4**b-4)/3));
   }
  }else{
   for(let i=1;i<p;i++){let inv=1;while((inv*i)%p!==1)inv++;R=add(R,pow(U,i),i%2?inv:-inv);}
   R=mul(R,pow(G,(p**(2*b)-1)/(p+1)));
  }
  if(b>=2&&R.size)throw Error("late stage survived");
  const old=cols;cols=[];
  for(let i=0;i<p;i++){const Ri=pow(R,i);if(Ri.size)for(const a of old)cols.push(mul(a,Ri));}
 }
 const piv=new Map();
 for(let a of cols)while(a.size){
  const i=Math.min(...a.keys()),x=a.get(i);
  if(!piv.has(i)){let inv=1;while((inv*x)%p!==1)inv++;piv.set(i,add(new Map(),a,inv));break;}
  a=add(a,piv.get(i),-x);
 }
 const r=(p===2||c===0||c===p-1?p:(p+1)/2)+Number(d>=2);
 if(piv.size!==r)throw Error([p,d,c,piv.size,r]);
}
```

This is the residue specialization of an integral carry read, not a claim about the integer prime-gap triangle.
