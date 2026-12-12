# The quartic packet yields an optimal-length group coordinate for antipodal clocks

The [mod-4 quartic decoder](https://github.com/eliottcassidy2000/math/commit/f7f9a007b5a99397b29a00737a1b9023d105bf65) needs two bits per raw coefficient. It also gives a canonical group quotient and an exact compression after the read. At dyadic half-length d=2^k≥2, the rotation classes form, under multiplication of the normalized phase followed by decoding, the finite abelian group
```
prod_(odd i, 3≤i<d) C_(2^ceil(log₂(d/i))).
```
The quartic packet can be reduced to exactly **d−1−k bits**, the information-theoretic optimum for rotation classes. This is a codec for the packet after it is read, not a claim that an observer can inspect just that many raw coefficients.

## Separate physical rotation from lift ambiguity

Let G=(Z[ζ]/4)^×, J=1+2Z[ζ] modulo 4, and ψ(r)=r³τ(r), where τ sends ζ to ζ^(−3). All normalized sign words A=(1−ζ)P(ζ)/2 reduce two-to-one onto the units of R=F₂[t]/t^d, t=1−ζ. In fact A=1+(1−ζ)T where T records the sign flips, so after mod 2 the only kernel is the all-flipped word. Physical rotation is multiplication by ζ=1+t in R. The mod-4 kernel theorem gives exactly
```
ψ(G)/ψ(J) ≅ R^× / <1+t>.
```
To see it in both directions, equality modulo ψ(J) means the ratio of the two packets is ψ(j), so dividing the source ratio by j puts it in ker ψ. Its mod-2 image is precisely rotational. Conversely any ratio with rotational mod-2 image differs from that rotation by an element of J. This explains why one can deliberately forget the lift without forgetting the clock.

## The group coordinates are the odd base indices

In R let g_i=1+t^i for each odd 1≤i<d. Its successive powers g_i^(2^a)=1+t^(2^a i) have exactly one representative at every nonzero filtration index below d. Multiplicative elimination in increasing index (multiply by an inverse when the next bit is set) converts every unit uniquely into products of those powers. Thus the g_i give an internal direct product of the stated orders. Quotienting by the i=1 generator removes precisely k bits. The surviving exponents use d−1−k bits because there are d−1 nonzero indices before removing the k powers of two. Rotation classes have exactly this cardinality, so no shorter fixed-length binary code is possible. The previous modular lifting decoder obtains a unit preimage, and this simple triangular elimination computes the compressed coordinate.

For example at d=16 the clock group is C8×C4²×C2⁴, with 11 bits instead of 32 raw bits. This is a multiplication law on rotation classes, not the ordinary pointwise product of two signed clocks.

## An exact raw-packet group size

Since ψ has rotational kernel modulo 2, its full kernel consists of a rotation phase multiplied by 1+2b where b=τ(b) mod 2. In the ζ basis, τ mod 2 permutes exponents by multiplication by −3 modulo d. On each valuation layer whose odd unit modulus is at least four this gives two orbits (the subgroup congruent to 1 mod 4); the half-turn layer and the zero exponent each give one. The total is 2k. Thus
```
|ker ψ|=d · 2^(2k)=d³,
|ψ(G)|=2^(2d−1−3k),
|ψ(J)|=2^(d−2k).
```
Here ψ(G) is the possible raw group image of arbitrary units, not a claim that all are realized by selected signed words. Its quotient above gives the exact physical count without enumeration. The replay checks 32,906 unit coordinates and rotations, and directly enumerates all mod-4 units at d=8, finding the predicted 512-element kernel.

```js
function replay(){
let groups=0,units=0,rotations=0;
for(const d of [2,4,8,16]){
 const mask=(1<<d)-1;
 const mul=(x,y)=>{let z=0;while(y){const b=y&-y;y^=b;const j=31-Math.clz32(b);z^=x<<j;}return z&mask;};
 const factor=x=>{const a=Array(d).fill(0);
  for(let i=1;i<d;i++)if(x>>i&1){let j=i;while(!(j&1))j>>=1;a[j]+=i/j;
   let inv=0;for(let t=0;t<d;t+=i)inv|=1<<t;x=mul(x,inv);
  }
  if(x!==1)throw Error("basis");return a;
 };
 const G=new Set();
 for(let x=1;x<=mask;x+=2){
  const a=factor(x),z=a.slice(2).join();
  if(z!==factor(mul(x,3)).slice(2).join())throw Error("rotation");
  G.add(z);units++;rotations++;
 }
 if(G.size!==2**(d-1)/d)throw Error("group order");
 const perm=Array.from({length:d},(_,i)=>(-3*i%d+d)%d);let seen=new Set(),c=0;
 for(let i=0;i<d;i++)if(!seen.has(i)){c++;let j=i;while(!seen.has(j)){seen.add(j);j=perm[j];}}
 if(c!==2*Math.log2(d))throw Error("orbit count");groups++;
}
let kernel=0;const d=8;
function mul(a,b){const y=Array(d).fill(0);for(let i=0;i<d;i++)for(let j=0;j<d;j++)
 y[(i+j)%d]=(y[(i+j)%d]+(i+j<d?1:-1)*a[i]*b[j])&3;return y;}
for(let w=0;w<4**d;w++){
 const a=Array.from({length:d},(_,i)=>(w>>(2*i))&3);
 if(!(a.reduce((z,x)=>z+x,0)&1))continue;
 const t=Array(d).fill(0);for(let i=0;i<d;i++){const j=(-3*i%(2*d)+2*d)%(2*d);t[j%d]=(j<d?a[i]:-a[i])&3;}
 if(mul(mul(mul(a,a),a),t).join()==="1,0,0,0,0,0,0,0")kernel++;
}
if(kernel!==d**3)throw Error("full kernel");
return {groups,units,rotations,kernel};}
console.log(replay());
```
