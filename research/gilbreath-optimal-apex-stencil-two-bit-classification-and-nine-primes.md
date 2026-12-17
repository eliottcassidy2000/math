# Which coefficients can a maximally sparse polynomial apex retain?

The [exact support minimum](https://github.com/eliottcassidy2000/math/blob/ffbf68affc6260cfb8bc971d3a575bd25d2b7c24/research/heraclitus_gilbreath_strict_apex_sharp_lucas_support_all_widths.md) is a statement about positions. Here are sharp **coefficient classifications** in the first two sparse families, and an actual prime witness for the width-nine formal minimum.

Let d=n−1 and write W(z)=Σw_j z^j for the apex stencil in a strict sign chamber of an increasing tape. Normalize the overall sign by w_0=1. Each endpoint is ±1 before normalization, because it has only one path through the difference triangle. For d≥2 the first fold of an affine input has constant differences and the next fold kills it, all as a linear computation in the fixed sign pattern. Hence W(1)=W′(1)=0. The odd positions are exactly the Lucas submasks of d.

## Exactly two bits: only one pattern unless the bits are adjacent

Write d=a+b with a<b powers of two. A minimum-support stencil has exactly the four sites 0,a,b,a+b. If w_(a+b)=1, the two equations force w_a=w_b=−1. Thus W=(1−z^a)(1−z^b), and the support-minimum result constructs it. If w_(a+b)=−1, then
```
w_a=−(a+b)/(b−a),    w_b=(a+b)/(b−a).
```
The ratio is 1+2/(b/a−1), an integer precisely when b=2a. In that case W=(1−z^a)^3 with coefficients (1,−3,3,−1) on the same four sites. It is also attainable: start with the first two unsigned differences, append one stride-a signed-difference block, then two blocks of the geometric sum 1+z+⋯+z^(a−1). As in the linked signed-block construction, each geometric sum factors into plus factors over the smaller dyadic strides, and all sign changes can be absorbed after the first stage. The resulting product is exactly (z^a−1)^3 and uses 3a stages. Thus among support-minimizing two-bit stencils, the largest order of vanishing at 1 is three for adjacent bits and two otherwise. At width 7 both options occur on genuine consecutive prime blocks: at 4,721 the cubic pattern occurs, and at 71,069 the flat pattern occurs.

## A single set bit: the third site is forced to be the midpoint

For d≥2 a power of two, minimum support is three. If a middle coefficient sits at j, the same two equations show that opposite endpoint signs would force that coefficient to vanish. Otherwise the endpoints both equal 1, the third coefficient is −2, and j=d/2. No other minimum-support stencil exists up to global sign. The formal minimum is attained on actual consecutive primes at width 9, for example
```
1124303, 1124317, 1124351, 1124353, 1124369,
1124377, 1124423, 1124429, 1124437
```
Only positions 0,4,8 contribute to the whole eventual polynomial apex in this strict chamber. The census below finds exactly four attaining windows with all nine primes below two million, among 3,240 strict windows. This witnesses actual support loss, not an actual pair of identical nine-prime jets or a passage to arbitrary prime widths. Compare the [actual several-width alias census](https://github.com/eliottcassidy2000/math/blob/799802e0ee56f12d86af191735e4d966db7f2aa5/research/gilbreath-polynomial-apex-actual-alias-widths-and-two-dyadic-jet-repair.md).

```js

const N=2000000,S=new Uint8Array(N+1),P=[];
for(let i=2;i<=N;i++)if(!S[i]){
 if(i>3)P.push(i);
 if(i*i<=N)for(let j=i*i;j<=N;j+=i)S[j]=1;
}
function stencil(Q){
 const sign=[],a=Q.slice();
 while(a.length>1){
  const s=[];
  for(let j=0;j<a.length-1;j++){
   const d=a[j+1]-a[j];if(!d)return null;
   s.push(Math.sign(d));a[j]=Math.abs(d);
  }
  a.pop();sign.push(s);
 }
 let w=[1];
 for(const s of sign.reverse()){
  const v=w.map((b,j)=>b*s[j]);
  w=[-v[0],...v.slice(0,-1).map((b,j)=>b-v[j+1]),v.at(-1)];
 }
 return w;
}
let strict=0, hits=[];
for(let i=0;i+9<=P.length;i++){
 const Q=P.slice(i,i+9),w=stencil(Q);if(!w)continue;strict++;
 if(w.filter(Boolean).length===3)hits.push(Q);
}
if(strict!==3240||hits.map(Q=>Q[0]).join()!=="1124303,1530953,1848023,1877609")throw Error("census");
for(const [a,b] of [[4721,"1,0,-3,0,3,0,-1"],[71069,"1,0,-1,0,-1,0,1"]]){
 const i=P.indexOf(a),w=stencil(P.slice(i,i+7));
 if(!w||w.map(x=>x*w[0]).join()!==b)throw Error("two-bit witness "+a);
}
console.log({strict,hits});

```
