# The wild quadratic obstruction to mixed-precision frame gluing

The [unramified frame theorem](https://github.com/eliottcassidy2000/math/commit/6867766f483a5e957d3b27238fa001c08868beeb) uses two separate facts: norm one implies a coboundary, and fixed frames reduce surjectively. **Neither survives wild quadratic ramification.** Here are exact obstruction sizes at every precision on a sufficiently deep logarithmic frame, and a two-vertex graph in which every separate-level system is soluble but the mixed-precision system is not.

## The size of the norm-one defect

Let L/K be a totally ramified quadratic extension of local fields of characteristic zero, σ its involution, δ its different exponent, and q the common residue cardinality. Normalize v_L to have value one on an upstairs uniformizer π. Write I_j for the j-th power of the upstairs maximal ideal. Suppose the frame depth e satisfies e>v_L(p)/(p−1), where p is the residue characteristic. Then the p-adic logarithm identifies U_e/U_(e+h) with I_e/I_(e+h), equivariantly for σ. This applies to the tournament gauge t↦1+nt at depth e=v_L(n); the normalized log coordinate divides by n only after taking the logarithm on I_e.

In I_e/I_(e+h), let N be the subgroup killed by 1+σ (log norm one) and let C be the image of 1−σ (coboundaries). Put
```
a = max(0, ceil((e+h)/2) − floor((e+δ)/2)),
b = max(0, ceil((e+h−δ)/2) − floor(e/2)).
```
Then |N|=q^(h−a), |C|=q^b, and the exact index is **q^(h−a−b)**.

For the first count, the trace ideal is the floor((e+δ)/2)-th power of the downstairs maximal ideal. This follows from the trace dual: a downstairs scalar y pairs integrally with I_e precisely when 2v_K(y)+e≥−δ, since the inverse different is I_(−δ). The zero test upstairs is the ceil((e+h)/2)-th power downstairs. This is the same trace filtration used in the [ramified tournament continuation card](https://github.com/eliottcassidy2000/math/commit/431d186221c8f1f0dd3d6e06fa18dfeaf40361d5), but it counts only the norm kernel, not the coboundary image.

For that image, O_L=O_K⊕π O_K because π is an Eisenstein quadratic generator. The coefficient of π in I_e ranges over the floor(e/2)-th downstairs ideal (the constant coefficient ranges over the ceil(e/2)-th). Thus (1−σ)I_e=(π−σπ)·p_K^floor(e/2). The leading factor has valuation δ, since it is the derivative of the minimal polynomial at π. Modding out at e+h gives b surviving downstairs digits. A compatible norm bit alone therefore omits an exact and quantifiable further obstruction.

## Concrete quadratic clock at two

Take L=Q₂(π), π²=2, σ(π)=−π. Then δ=3, and n=4 gives e=v_L(n)=4, deep enough for the logarithm. In normalized log coordinates, t=A+Bπ at precision h has
```
A modulo 2^ceil(h/2),   B modulo 2^floor(h/2).
```
Its log norm is 2A and its coboundary is 2Bπ. The index |N/C| is two at precision one and **four at every precision h≥2**. For example, π is norm zero at all precisions, but is not a coboundary as soon as h≥2. Thus taking more digits does not wash out this obstruction.

## Soluble at every separate level, insoluble together

Use two vertices, full precision six, and normalized log coordinates. At the first vertex impose a semilinear self-loop with zero translation; at the second impose a self-loop with translation 4π. Compare the vertices by an identity edge at precision four. The loop equations require, respectively,
```
2B = 0 mod 8,     2B = 4 mod 8 .
```
They are individually soluble, with B≡0 and B≡2 modulo four. The comparison at π⁴ requires B to agree modulo four, so there is no joint solution. Yet through precision four the 4π translation vanishes and the connected active graph has a solution. At precisions five and six the comparison is absent and the two components each have solutions. Consequently the separate-level existence criterion from the unramified setting fails, **even when using actual coboundary solvability in every component, not just the norm test**.

If the comparison is retained to precision three instead, B only has to agree modulo two, so the two residue constraints agree and exactly 64 assignments survive at full precision six. In general it is the **image of higher fixed-frame sets under reduction**, not just the lower fixed set, that must be retained on a ramified seam. This is an obstruction in a specified finite local comparison model, not evidence for or against an absolute base.

## Replay

```js
const mod=(a,b)=>(a%b+b)%b;
const dims=h=>[2**Math.ceil(h/2),2**Math.floor(h/2)];
const vals=h=>{const [A,B]=dims(h);return Array.from({length:A*B},(_,i)=>[i%A,(i-i%A)/A]);};
const red=(v,h)=>v.map((x,i)=>mod(x,dims(h)[i]));
const key=x=>x.join();
const out=[];
for(let h=1;h<=10;h++){
 const V=vals(h),N=V.filter(([a,b])=>key(red([2*a,0],h))==="0,0").length,C=new Set(V.map(([a,b])=>key(red([0,2*b],h)))).size;
 const idx=2**(h===1?1:2);if(N/C!==idx)throw Error(h);out.push([h,N,C,idx]);
}
const F=(rhs,h)=>vals(h).filter(([a,b])=>key(red([0,2*b],h))===key(red(rhs,h)));
const L=F([0,0],6),R=F([0,4],6);
const total=j=>L.flatMap(a=>R.filter(b=>key(red(a,j))===key(red(b,j)))).length;
if(total(4)!==0||total(3)!==64||F([0,4],4).length!==8)throw Error([total(4),total(3)]);

console.log(out,total(4),total(3));
```
