# Endpoint-obstructing Nim masks require square-root scale

The [arbitrary Nim erasure criterion](https://github.com/eliottcassidy2000/math/commit/643d05ee3010ba95a8957337c73f163f45b42fe6) gives an explicit mask of size about 2·2^(d/2) that makes four nonlinear descendants completely unpredictable, through a global polar-radical vector with both endpoint entries one. This scale is necessary. Every such mask on the d-cube has size at least the least odd integer ≥2^((d+1)/2). Its exact minimum for d=2,…,6 is 3,5,7,11,15, agreeing there with the earlier balanced construction. The exact constant in general remains open.

## A Boolean zeta uncertainty inequality

Let Z be the lower inclusion zeta transform over F₂ on m coordinates, and write |f| for Hamming support size. If f(∅)=1, then
```
|f| · |Zf| ≥ 2^m.
```
Induct on m. Split f into slices f₀,f₁ according to the last coordinate, so the transformed slices are Z'f₀ and Z'(f₀+f₁). Write w=|f₀|+|f₁|. If f₁(∅)=0, both input slices to those two transforms have constant one and support size at most w. Each transformed slice has size at least 2^(m−1)/w by induction, proving the inequality. If f₁(∅)=1, apply the induction separately to f₀ and f₁. Both |Z'f₀| and |Z'f₁| are bounded by |Zf| (for the latter, add the transformed slices). Hence |Zf|≥2^(m−1)/min(|f₀|,|f₁|)≥2^m/w. The zero-dimensional base is immediate.

## Apply it to a radical fixed vector

In the comparability radical, f is fixed by the tensor of A=[[1,1],[1,0]], as in the earlier criterion. This tensor is the lower zeta transform followed by coordinatewise complement of its output, so it preserves the zeta support size. Split a fixed vector f by any coordinate into f₀,f₁. The lower block of the fixed-vector equation is f₁=A^(⊗(d−1)) f₀, and the original empty-endpoint condition says f₀(∅)=1. The inequality therefore gives |f₀||f₁|≥2^(d−1). Thus |f|≥2^((d+1)/2). A global radical vector with empty-endpoint entry one has odd support by its empty row equation, giving the stated rounding. Since any completely obstructing mask in the four exceptional maps must contain one such support, this proves a dimension-uniform lower bound on the size of those masks.

## Exact small minima

Enumerate the image of the fixed-space projector I+A^(⊗d)+(A²)^(⊗d) by binary elimination on its projected coordinate impulses. Their columns at index a are the XOR of the impulse at a, the downset of a^c, and the upset of a^c. Iterate every word in the resulting basis by a Gray-code counter, and minimize its popcount subject to the empty bit being one. The other endpoint is automatic. This checks all fixed-space words through d=6 (dimension 22 at the last size).

~~~js
const result=[];
for(let d=2;d<=6;d++){
 const n=1<<d,L=n-1,basis=new Map;
 for(let a=0;a<n;a++){
  const c=L^a;let v=1n<<BigInt(a);
  for(let j=0;j<n;j++){
   if((j&c)===j)v^=1n<<BigInt(j);
   if((j&c)===c)v^=1n<<BigInt(j);
  }
  while(v){const i=v.toString(2).length-1;
   if(basis.has(i))v^=basis.get(i);else{basis.set(i,v);break;}
  }
 }
 const B=[...basis.values()];let v=0n,best=n+1;
 for(let m=1;m<2**B.length;m++){
  v^=B[31-Math.clz32(m&-m)];
  if(!(v&1n))continue;
  let x=v,w=0;
  while(x&&w<best){x&=x-1n;w++;}
  if(!x&&w<best)best=w;
 }
 result.push(best);
}
if(result.join()!=="3,5,7,11,15")throw Error(result);
~~~
