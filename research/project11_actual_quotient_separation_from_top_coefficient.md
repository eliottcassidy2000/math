# The top residue coefficient restores the separation lost by quotient projection

In the [actual mod-25 residual chart](https://github.com/eliottcassidy2000/math/blob/b3344cbf6f24856dc29d93eb9886c1033f8f30d2/research/project11_actual_fourth_defect_movable_quotient_three_reads.md), write the numerator and denominator residue marks as a,b, and t=b−a in F5. The [475-report two-form projection](https://github.com/eliottcassidy2000/math/blob/9367291bd73f12ebd52fbefb10fb7c94bc2225be/research/project11_actual_quotient_two_form_projection_collision_spectrum.md) does **not** preserve t. The two merged residue labels are

| Projected residue | Mark pairs (a,b) | Separations |
|---|---|---|
| (3,0) | (1,4), (2,1) | 3,4 |
| (4,3) | (3,2), (3,4) | 4,1 |

So the [named-phase erasure strategy](https://github.com/eliottcassidy2000/math/blob/e38af62fa406aad9058ae5372a1a3470f9af720e/research/project11_actual_frobenius_offset_three_named_reads_20261215.md) cannot select its omitted phase c=2t+1 from that projected report. In contrast the single **coefficient of Y^4 modulo 5** in the original quotient equals **3t**. No reconstruction of a or b is needed. This is, up to a nonzero scalar, the only linear F5 read on the five original coefficients that separates all four signed separations and the diagonal. Within rank-two projections of the published three-form bank (u,v,w), the only residue kernel that preserves separation is (1,2,1), i.e. the read (v−2u,w−u). It keeps 16 off-diagonal residue labels and all separations, rather than 18 improperly mixed labels.

## Why the top coefficient works

The mechanism extends to any odd prime p and a split monic P of degree m<p with distinct residues. In Fp[Y]/(Y^p−Y−1), the conjugates of Y are Y+i for i∈Fp. Their power sums vanish below p−1 and equal −1 in degree p−1; thus minus the trace of an element is its top coefficient in this basis. The trace of each (Y+z)^−1, z∈Fp, is −1 by the logarithmic derivative of Y^p−Y−1. In the partial fractions of P(Y+a)/P(Y+b)−1 the simple-pole residues sum to m(a−b), the coefficient of Y^−1 at infinity. Taking traces shows the top coefficient is exactly m(a−b). For P(Y)=Y²−1 and p=5 this is 3t. The actual residuals reduce to these split quadratics, so the calculation uses only the first digit of the actual chart, not a quadratic assumption at higher precision.

The remaining uniqueness claims are finite projective-direction checks below. A separation read is a residue address for choosing further tests; it is not itself the affine incompatibility or a certificate of a common Lean pivot.

```js
const m=x=>(x%5+5)%5,mul=(a,b)=>{let z=Array(9).fill(0);for(let i=0;i<5;i++)for(let j=0;j<5;j++)z[i+j]+=a[i]*b[j];for(let i=8;i>=5;i--){z[i-5]+=z[i];z[i-4]+=z[i];}return z.slice(0,5).map(m);},pow=(a,n)=>{let r=[1,0,0,0,0];while(n){if(n&1)r=mul(r,a);a=mul(a,a);n>>=1;}return r;};const Q=a=>[m((a+1)**2-1),m(2*(a+1)),1,0,0];const L=x=>{const [a,b,c,d,e]=x;return [m(c-3*b-a),m(d-2*b-4*a),m(e-2*b-2*a)];};const R=[];for(let a=0;a<5;a++)for(let b=0;b<5;b++)if(a!==b){const x=mul(Q(a),pow(Q(b),3123));R.push([a,b,m(b-a),L(x),x]);}R.push([0,0,0,L([1,0,0,0,0]),[1,0,0,0,0]]);
const all=[];
for(let n=1;n<5**5;n++){
 let t=n,w=Array.from({length:5},()=>{let v=t%5;t=(t-v)/5;return v;});
 if(w.find(Boolean)!==1)continue;
 const H=new Map();
 for(const [a,b,d,_,x] of R){const k=m(x.reduce((s,v,i)=>s+v*w[i],0));if(!H.has(k))H.set(k,new Set);H.get(k).add(d);}
 if([...H.values()].every(S=>S.size===1))all.push(w);
}
const zs=[],coll=[];
for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++){
 const p=[a,b,c],i=p.findIndex(Boolean);if(i<0||p[i]!==1)continue;
 const H=new Map();
 for(const [a,b,d,x] of R){const k=x.flatMap((v,j)=>j===i?[]:[m(v-p[j]*x[i])]).join();
   H.set(k,(H.get(k)||[]).concat([[a,b,d]]));}
 const C=[...H].filter(([k,A])=>new Set(A.map(r=>r[2])).size>1);
 if(!C.length)zs.push([p,H.size]);
 if(p.join()==="1,4,4")coll.push(...C);
}
if(JSON.stringify(all)!=="[[0,0,0,0,1]]"||JSON.stringify(zs)!=="[[[1,2,1],17]]"||coll.length!==2)throw Error([all,zs,coll]);
console.log({all,zs,coll});
```
