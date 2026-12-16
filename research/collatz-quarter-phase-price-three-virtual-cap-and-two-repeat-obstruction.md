# The zero-price-four virtual cap is 7708, but a fixed square-class bank still needs 8064 infinitely often

Keep the actual quarter-phase order coefficients, one wrong raw read, fourteen product owners, and **no price-four product**. Here a cap is a cap on the integer crossing phase y≈4P/N, not the side length of the square. The [one-repeat construction](https://github.com/eliottcassidy2000/math/blob/03a141aec58ab23301ca26ce1a83961062ba4018/research/collatz-quarter-phase-zero-price-four-original-pell-bank.md) has phase cap 8064. Allowing any number of repeats changes the exact bound for a virtual inventory, but not for an infinite fixed-square-class realization on either original rail.

* **Virtual integer products:** the exact cap is **7708**, attainable with twelve distinct phases. At this cap there are exactly 70 valid 14-row phase multisets; 13 have only two excess repeats. At cap 7707 none works.
* **A fixed finite pool for the noncentral product square classes:** the smallest cap attainable at infinitely many original T on either rail is **8064**. Below that cap, every 14-row design has two repeated phases with provably incompatible normalized nonzero offsets. Fixing their square classes creates a genus-one obstruction even on a *single* rail. This does not resolve the unrestricted physical cap.
* The [two-rail shared-conic ansatz](https://github.com/eliottcassidy2000/math/blob/67261cf11037f9fd20da767ceb590b399cbd948f/research/collatz-quarter-phase-synchronized-fourteen-original-rails-shared-conic.md) with a common zero seed for the auxiliary difference of squares does not apply to these two distinct offsets **on the same rail**: that shared conic has no positive-parameter real points. This is an obstruction only for that ansatz.

## Exact phase inventory

The [weighted quota](https://github.com/eliottcassidy2000/math/blob/ee80271fd780b89f1e8ca40100c80c09b9003b7d/research/collatz-quarter-phase-forced-product-strip-quota.md) forces all 14 products to have price three and each within-scale pair to have exactly three hits. The only full price-three phases under 8064 have phase divisible by four, and a row of price three at one of those phases must hit the entire divisibility mask: dropping any endpoint strictly lowers the price. The other two exceptional divisibility masks have price four and proper subsets of price at most two. Thus every legal price-three row has exactly its centered 20-bit word. Its centered word also persists for unit-sized nonzero offsets in that window; this follows from the nonzero lower and upper threshold margins (each endpoint has d_i and 48−d_i positive and each divisor quotient in the displayed witness is at least 8). Repeated phases in the virtual menu can therefore be replaced by distinct integer products without needing them to factor. One witness with just two repeats is
```
1472,3612,4032,4888,5828,6136,6192,7224,7316,7316,7488,7544,7544,7708.
```

The replay exhausts multisets by picking an unfinished vertex and filling *all* of its remaining incidence demand before excluding its incident phases. Reusing the same phase in that step is allowed. A terminal candidate is tested against all 190 pairs. Under cap 8064 there are 91 passing multisets at 8063; every one has a pair of repeated phases y,z such that y/4 and z/4, after dropping their gcd, are too large to support matching nonzero offsets. The replay tests the exact signed strip bounds on both rails.

## Why two repeats can beat one virtually, but not in fixed square classes

Put l=y/4, l'=z/4. Since the two chosen phases repeat and physical products must differ, each has at least one product lN+c or l'N+c' with c,c' nonzero integers. Equality c/l=c'/l' would force |c|≥l/g and |c'|≥l'/g, where g=gcd(l,l'). The finite check shows that on each rail at least one of these violates its strip bound. Thus the two proportional-leading quadratics in v have different normalized constants, and **cannot share a root**, because they are normalized copies of the same N(v) with distinct constants. Neither has a double root: |c/l|<1 while k²/(4ℓ)>1 on either named rail. Imposing any fixed square classes on both products gives a squarefree quartic by multiplication, hence finitely many integral parameters by [Siegel's genus-one theorem](https://doi.org/10.1017/S0305004100045904). There are only finitely many phase menus, offsets and selected square classes, so an infinite bank below cap 8064 is impossible under the fixed-pool condition. At cap 8064 the one-repeat Pell construction supplies the matching infinite upper bound.

Finally suppose the two products are normalized at the common seed v₀≥6145, with v₀ on the original rail, so both constants are one in x=v−v₀. Write D=2ℓv₀+k and B_i=N(v₀)+c_i/l_i. Their linear and quadratic coefficients are u_i=D/B_i and w_i=ℓ/B_i. With distinct normalized offsets, the unique shared-conic slopes of the cited ansatz satisfy
```
       γ₁+γ₂=2ℓ/D,   γ₁−γ₂=(D/2)(1/B₁−1/B₂).
```
Since |k|<2ℓ and |c_i/l_i|<1, elementary bounds at v₀≥6145 give 0<γ_i<0.6/v₀, u_i>1.49/v₀, and w_i>0.8/v₀². Therefore α=γ_i²−w_i<0 and β=2γ_i−u_i<0. The forced conic z²=αx²+βx is impossible for x>0. This rules out synchronizing the two off-center products with that particular two-affine-square, zero-seed factorization. Other fixed or varying parametrizations are not ruled out by this real-conic test.

```js
const a=[164,184,84,124,94,144,104,129,59,64],w=[1,2,1,1,2,1,1,2,2,1];
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r},g=(a,b)=>b?g(b,a%b):a;
function window(y,r,j){
 const d=a.map(x=>(x*j-4*r+6144)%6144);
 const I=a.flatMap((x,i)=>y%x?[]:[i]);
 return [Math.max(...I.map(i=>Math.ceil(-y/a[i]*d[i]/4))),
   Math.min(...I.map(i=>Math.ceil(y/a[i]*(48-d[i])/4)-1))];
}
function scan(cap){
 let X=[];
 for(let y=1;y<=cap;y++){
  const J=a.flatMap((v,i)=>y%v?[]:[i]);
  if(J.reduce((s,i)=>s+w[i],0)!==3)continue;
  if(y%4)throw Error("bad price-three phase");
  const word=a.reduce((s,v,i)=>{const b=Math.floor(y/v)&1;
    return s|(b<<i)|((b^Number(y%v===0))<<(i+10));},0);
  X.push({y,J,word});
 }
 const by=a.map((_,i)=>X.flatMap((r,j)=>r.J.includes(i)?[j]:[])),use=[],N=a.map(()=>3);
 let good=0,minRepeat=15;
 function go(block){
  if(N.every(x=>!x)){
   if(use.length!==14)throw Error("weight");
   const M=Array.from({length:20},(_,i)=>use.reduce((s,j,h)=>s|((X[j].word>>i&1)<<h),0));
   if(!M.every((x,i)=>M.slice(0,i).every(y=>pop(x^y)>=3)))return;
   good++;
   minRepeat=Math.min(minRepeat,14-new Set(use).size);
   if(cap<8064){
    const R=[...new Set(use.filter((j,i)=>use.indexOf(j)<i))].map(j=>X[j].y);
    if(!R.some((y,i)=>R.slice(i+1).some(z=>{
     const h=g(y/4,z/4);
     return [[297,4915],[1227,1229]].every(([r,j])=>
       [y,z].some(u=>Math.max(...window(u,r,j).map(Math.abs))<u/(4*h)));
    })))throw Error("no incompatible repeated pair");
   }
   return;
  }
  let v=-1,J,b=Infinity;
  for(let i=0;i<10;i++)if(N[i]){
   const Q=by[i].filter(j=>!(block>>BigInt(j)&1n)&&X[j].J.every(k=>N[k]>0));
   const merit=Q.length**N[i];if(!merit)return;
   if(merit<b){b=merit;v=i;J=Q;}
  }
  const B=by[v].reduce((s,j)=>s|1n<<BigInt(j),block);
  function take(i,k){
   if(!k){go(B);return;}
   for(;i<J.length;i++){
    const j=J[i],I=X[j].J;if(!I.every(v=>N[v]>0))continue;
    I.forEach(v=>N[v]--);use.push(j);take(i,k-1);use.pop();I.forEach(v=>N[v]++);
   }
  }
  take(0,N[v]);
 }
 go(0n);return [good,minRepeat];
}
for(const [c,n,r] of [[7707,0,15],[7708,70,2],[8063,91,2],[8064,114,1]])
 if(scan(c).join()!==[n,r].join())throw Error("census");
```
