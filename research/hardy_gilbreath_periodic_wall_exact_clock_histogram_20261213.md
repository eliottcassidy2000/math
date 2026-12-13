# Exact clock laws for a Gilbreath corridor with a periodic binary wall

[Shannon's binary-wall retirement theorem](https://github.com/eliottcassidy2000/math/commit/620d652bf702ac59e93de2bbac27621f61587e37) makes every finite corridor binary when the wall has infinitely many ones, and preserves precisely the original row parity. We refine its general period bound to a complete histogram over initial parities. This is a forced finite strip result, not a certificate that a given wall appears in consecutive prime gaps.

## Statement

Take a nonzero binary wall of least time period P=Hm, with H a power of two and m odd. In a width-d strip, let r be the multiplicity of z+1 in the wall's monic minimal shift polynomial over F₂. Compute it without factoring:

1. XOR the wall symbols at time indices in each phase class modulo H; this gives a binary H-word w.
2. Apply cyclic forward difference Δ=1+E to w until it vanishes. The least such number is r, with r=0 if w was zero.

Every exact eventual whole-row period is P times a power of two. The number of initial parity rows whose period divides P·2^s is exactly:

- If r>0: all 2^d if H·2^s≥r+d, else none. Thus the eventual period is independent of every initial height, not just its parity.
- If r=0: 2^min(d,H·2^s). Subtract successive cumulative counts for exact period multiplicities.

Example at width 5: the least-period-three wall 100 forces period 24 on every row. Wall 110 also has least period three, but its exact period counts are 2, 2, 12, 16 at periods 3, 6, 12, 24 respectively. Thus equal wall periods do not imply equal strip clocks.

## Proof

After retirement, number columns from wall b=x₀ to far column x_d. Here Δx_j=x_(j−1), so b=Δ^d x_d, and x_d alone determines the entire time tape of every other column. Conversely every solution for the far-column time tape gives a valid binary strip by these differences. Any two such solutions differ by an element of ker Δ^d, and specifying the initial d bits of the far-column tape determines this homogeneous solution. Equivalently the d independent initial spatial parity bits are its successive initial time differences, an invertible triangular read. We may analyze the binary evolution directly from those initial parities: it agrees with the integer strip mod 2 even before retirement. The phase relative to the wall is kept.

For any periodic tape x with minimal shift polynomial f_x, the minimal polynomial of Δ^d x is f_x/gcd(f_x,(z+1)^d), by divisibility in F₂[z]. Every irreducible factor other than z+1 therefore has the same multiplicity for b and x_d. If r>0, the multiplicity at z+1 for x_d is exactly r+d. If r=0, the possible additional primary tape is precisely an arbitrary element of ker Δ^d: there is a unique solution with zero (z+1)-primary part, obtained by inverting Δ^d on the other primary components of b. The kernel tapes whose minimal exponent is at most K form ker Δ^min(d,K), of dimension min(d,K).

All odd-order factors of the clock are unchanged, and multiplying P by 2^s raises the multiplicity of every factor of z^P−1 to H·2^s. No extra odd period is needed: all roots away from 1 come from the wall, the extra 1-root only adds a dyadic factor. The wall is a difference of x_d, so no clock can be shorter than P in divisibility order. These facts give the count.

For the factor-free read of r, let Q=Σ_(v=0)^(m−1) E^(Hv). On P-periodic tapes Q is the projection onto the E^H-invariant space: sum every cyclic subgroup element, using m odd over F₂. On that space Δ^H=0; on the complementary space Q=0 and E^H−1 is invertible. Consequently Qb is the primary part at z+1, with the H phase-XOR symbols given above.

## Marked transfer

This is the same projection-by-phase operation as [cyclic Pascal stable/vanishing splitting](https://github.com/eliottcassidy2000/math/commit/09f57be43c4ecf3c0d7b3d1cd81f74db2bff3b3b), but the nilpotent part now *extends* through a forcing equation instead of being discarded. The phase mark matters: the histogram counts parity rows at a fixed wall phase and does not quotient by time rotation. The same relation suggests a valuation-based clock extension on the torus, not a semilinear descent from these finite strips.

Replay: 471 least-period nonzero walls through period eight, every parity vector through width seven (119,634 binary cases), and 10,833 corresponding nonbinary launches checked for matching post-retirement behavior.

```js
const pow2=n=>{let h=1;while(h<n)h*=2;return h};
const period=a=>{for(let p=1;p<=a.length;p++)if(a.length%p===0&&a.every((v,i)=>v===a[i%p]))return p};
let cases=0, walls=0, binaryTrails=0;
for(let P=1;P<=8;P++)for(let w=1;w<2**P;w++){
 const b=Array.from({length:P},(_,i)=>(w>>i)&1);
 if(period(b)!==P)continue;
 walls++;
 const H=P&-P;
 let projected=Array.from({length:H},(_,i)=>b.reduce((s,v,j)=>s^(j%H===i?v:0),0)),r=0;
 while(projected.some(Boolean)){
  projected=projected.map((v,i)=>v^projected[(i+1)%H]);
  r++;
 }
 for(let d=1;d<=7;d++){
  const bound=P*pow2(d+1), counts=new Map();
  for(let n=0;n<2**d;n++){
   let ini=Array.from({length:d},(_,i)=>(n>>i)&1), x=ini, obs=[];
   for(let t=0;t<bound;t++){
    obs.push(x.at(-1));
    x=x.map((v,k)=>v^(k?x[k-1]:b[t%P]));
   }
   if(x.join('')!==ini.join(''))throw Error('did not return');
   const p=period(obs);counts.set(p,(counts.get(p)||0)+1);
   if(p%P)throw Error('lost wall period');
   if(n%13===0){
    let y=ini.map((v,i)=>v+(i%2===0?2:0)),t=0;
    while(y.some(v=>v>1)){
     y=y.map((v,k)=>Math.abs(v-(k?y[k-1]:b[t%P])));
     t++;if(t>10000)throw Error('no retirement');
    }
    if(y.at(-1)!==obs[t%bound])throw Error('wrong retained parity');
    binaryTrails++;
   }
   cases++;
  }
  for(let s=0;2**s<=pow2(d+1);s++){
   const K=H*2**s;
   const expect=r?(K>=r+d?2**d:0):2**Math.min(d,K);
   const actual=[...counts].filter(([p])=>(P*2**s)%p===0).reduce((v,[,c])=>v+c,0);
   if(expect!==actual)throw Error(JSON.stringify({P,w,r,d,s,expect,actual}));
  }
 }
}
console.log({walls,cases,binaryTrails});
```
