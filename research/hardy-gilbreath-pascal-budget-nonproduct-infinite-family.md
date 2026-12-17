# An infinite prescribed-budget Pascal family where no coordinate product is optimal

The [all-width deficit theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/c835ab1ac8abe2f881c4b5184b80e55b0303e023/research/gilbreath-truncated-pascal-all-width-exact-deficit.md) attains the minimum *sum* of coefficient and output support with a coordinate product. That construction does **not** optimize the output at every fixed coefficient budget. In the binary marked collar, take width `n=7·2^t` and coefficient budget `3·2^j`, 0≤j≤t. A nonproduct has output support `3·2^(t−j)`, while every admissible coordinate product has output support at least `(7/2)·2^(t−j)`. More precisely the coordinate-product optimum is `4·2^(t−j)` if j=t and `7·2^(t−j−1)` otherwise. We do not claim the nonproduct gives the full optimum at every lifted width.

## The seven-point seed and the exact lift

On the first seven Boolean masks in three bits, the polynomial `1+x₀+x₁` over F₂ has three coefficients and three nonzero values: the 1 occurs when the bottom two bits agree, except the all-one top mask is absent. The available coordinate products `∏(1+x_i)` have support pairs `(1,7),(2,4),(4,2),(7,1)`, distinguished by number of selected coordinates. In particular a coordinate product with budget three cannot get below four outputs.

Width `7·2^t` is the Cartesian product of this seven-mask high downset with a full t-bit low cube. Use the three-coefficient seed on the high bits and select any j low bits for a coordinate product. Coefficient and value counts multiply, giving the stated feasible pair. For any coordinate product, let s be the number of its selected low bits. Its support pair has the form `(C₀·2^s,V₀·2^(t−s))`, with one of the four pairs above. Under the budget, the largest possible s is at most j+1, j, j−1, or j−2, respectively. Those bounds give lower output factors 7/2,4,4,4 in units of 2^(t−j), ignoring infeasible negative indices. The first is attained if j<t by choosing j+1 low bits and no high bit. At j=t it is unavailable, and selecting a high bit and all t low bits attains the second factor 4.

## Finite frontier replay

As a separate check, the binary census of all constant-one coefficient masks at widths 2–24 finds exactly the following (width,budget) where the optimal output beats all coordinate products:
`(7,3), (13,3), (13,5), (13,6), (14,3), (14,6), (15,3), (15,7), (21,5)`.
For instance width 21 with budget 5 needs only 5 outputs, versus 6 for coordinate products. The census uses Gray order to update one coefficient cone at a time.

```js

const pop=n=>{n-=(n>>>1)&0x55555555;n=(n&0x33333333)+((n>>>2)&0x33333333);return Math.imul((n+(n>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
function go(n){
 const z=Array(n).fill(0);for(let i=0;i<n;i++)for(let x=0;x<n;x++)if((x&i)===i)z[i]|=1<<x;
 let best=Array(n+1).fill(n),arg=Array(n+1).fill(0),y=z[0],m=0,c=1;
 for(let t=0;t<2**(n-1);t++){
  if(t){let j=31-Math.clz32(t&-t);m^=1<<j;c+=((m>>j)&1)*2-1;y^=z[j+1];}
  let w=pop(y);if(w<best[c]){best[c]=w;arg[c]=(m<<1)|1;}
 }
 const prod=Array(n+1).fill(n);for(let s=0;s<2**Math.ceil(Math.log2(n));s++){let c=0,v=0;for(let x=0;x<n;x++){if((x&s)===x)c++;if(!(x&s))v++;}prod[c]=Math.min(prod[c],v);}
 for(let k=1;k<=n;k++){if(best[k-1]<best[k]){best[k]=best[k-1];arg[k]=arg[k-1];}prod[k]=Math.min(prod[k],prod[k-1]);}
 return {n,breaks:best.flatMap((v,k)=>k===1||v<best[k-1]?[[k,v]]:[]),fails:best.flatMap((v,k)=>v<prod[k]?[[k,v,prod[k],arg[k]]]:[])};
}
const a=Array.from({length:23},(_,i)=>go(i+2)).flatMap(x=>x.fails.map(f=>[x.n,f[0]]));
if(JSON.stringify(a)!=="[[7,3],[13,3],[13,5],[13,6],[14,3],[14,6],[15,3],[15,7],[21,5]]")throw Error(JSON.stringify(a));

```

This extends the distinction in the [one-hole prescribed-budget result](https://github.com/eliottcassidy2000/math/blob/debc96cdb6d2e20183a2be9b3a44854fc68ae225/research/gilbreath-one-hole-apex-all-budget-antipodal-threshold.md) to a family with a growing missing block. It is a local binary support statement, not a claim that its masks arise from consecutive primes or settle the leading-one wall.
