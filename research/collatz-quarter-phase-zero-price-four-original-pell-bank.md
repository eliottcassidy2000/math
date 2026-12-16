# Fourteen quarter-phase products with no price-four strip

The [fourteen-owner quota](https://github.com/eliottcassidy2000/math/blob/ee80271fd780b89f1e8ca40100c80c09b9003b7d/research/collatz-quarter-phase-forced-product-strip-quota.md) asks whether one can avoid a price-four product by buying a third owner for scale 0. **Yes, on each original rail separately and at infinitely many original parameters T.** The new bank takes one read at each of thirteen center products, plus one off-center read at phase 7708. Every product has price exactly three. This avoids the price-four Pell lift, not the [bounded-square-class obstruction to synchronizing the two rails](https://github.com/eliottcassidy2000/math/blob/57eceb697f2b3917d144a75340975e67b32fe7cd/research/collatz-quarter-phase-pell-two-rail-synchrony-genus-one.md#extension-every-optimal-fourteen-owner-bank-has-to-expose-such-a-product).

## One repeated phase is enough

Use the ten original coefficients
```
a = [164,184,84,124,94,144,104,129,59,64].
Y = [7708,7708,7544,5828,5704,7316,2392,6136,7488,3776,8064,6192,3612,7224].
```
Here phase y means product yN/4; shift only the second 7708 product by c=65 on plus and c=52 on minus. For a center product, the lower-order quotient is floor(y/a_i), and the higher-order quotient subtracts one exactly when a_i divides y. This holds for sufficiently large original roots, since the phase gaps are then much larger than a fixed offset. The repeated phase hits scales 0 and 4; its common active interval above the center has width 470 on plus and 94 on minus, so these shifts do not change the word. The code below checks all 190 pair distances on both T=1 seeds and the stabilized center words. The sharp lower bound of 14 is the [nine-pair two-units-per-product cut](https://github.com/eliottcassidy2000/math/blob/ee80271fd780b89f1e8ca40100c80c09b9003b7d/research/collatz-quarter-phase-forced-product-strip-quota.md).

In the restricted full-strip menu with thirteen distinct phases and one repeat, phase 7708 is the only possible repeat, and 8064 is the minimum possible largest phase. This is a phase bound in that menu, not an unrestricted optimum radius. For zero price-four, the price requirement forces all fourteen rows to have price exactly three and every within-scale pair to have exactly three hits. Thus both scale-0 phases must occur, one twice. Enumerate the remaining phase set with those exact degree constraints, then check cross-scale distances. The code gives 10 degree-feasible sets and no code with repeat 7544, versus 30 degree-feasible sets and two codes with repeat 7708 at cap 8555. Below 8064 neither repeat works.

## Keeping the original parameter by Pell

Put U=6144·2124T+j, V=6144T+1, N=UV, with j=4915 or 1229. Each of the thirteen center products is literally (U,(y/4)V), with integer y/4≤2016<2124. For the exceptional product let P(v)=1927N+c=A v²+B v+c, with v=6144T+1, A=1927·2124 and B=1927(j−2124). At T=1, it factors as follows:
```
plus  c=65 : 12,075,030 · 12,802,201
minus c=52 : 12,225,819 · 12,640,733
```
Call this product P₁. The conic P(v)=P₁z² becomes
```
(2Av+B)² − 4AP₁ z² = B²−4Ac.
```
The coefficient 4AP₁ is positive nonsquare (checked below). Start from the T=1 integral point and multiply by successive powers of a positive Pell unit. A suitable positive power acts as the identity on the two integer coordinates modulo 2A·6144, so v stays in its original residue class and T grows without bound. Each exceptional product is now the seed factor pair multiplied by z. The exact inequality 1927·(larger seed factor)²<2124P₁ ensures both scaled coordinates fit the common original square for all sufficiently large T: asymptotically the square radius is √(2124N). That square also stays below the 145-times-least-order product bound. This yields fourteen distinct product owners without any price-four row, on each rail individually.

```js
const a=[164,184,84,124,94,144,104,129,59,64],w=[1,2,1,1,2,1,1,2,2,1];
const Y=[7708,7708,7544,5828,5704,7316,2392,6136,7488,3776,8064,6192,3612,7224];
const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
function row(y){
 return a.reduce((s,b,i)=>{const q=Math.floor(y/b)&1;return s|(q<<i)|((q^Number(y%b===0))<<(i+10));},0);
}
function ok(rows){
 const M=Array.from({length:20},(_,i)=>rows.reduce((s,x,j)=>s|((x>>i&1)<<j),0));
 return M.every((x,i)=>M.slice(0,i).every(y=>pop(x^y)>=3));
}
function enumerate(cap,Y0){
 const R=[];
 for(let y=1;y<=cap;y++){
  const I=a.flatMap((b,i)=>y%b===0?[i]:[]);
  if(I.reduce((s,i)=>s+w[i],0)===3)R.push({y,I});
 }
 const by=a.map((_,i)=>R.flatMap((x,j)=>x.I.includes(i)?[j]:[]));
 const i=R.findIndex(x=>x.y===Y0),j=R.findIndex(x=>x.y===(Y0===7544?7708:7544));
 if(i<0||j<0)return [0,0];
 const use=[i,i,j],need=a.map(()=>3);for(const k of use)for(const v of R[k].I)need[v]--;
 let objects=0,words=0;
 function go(excluded,N){
  if(N.every(x=>!x)){objects++;if(use.length!==14)throw Error("rows");words+=Number(ok(use.map(j=>row(R[j].y))));return;}
  let v=-1,J=[],best=Infinity;
  for(let i=0;i<10;i++)if(N[i]){
   const L=by[i].filter(j=>!excluded.has(j)&&R[j].I.every(k=>N[k]>0));
   if(L.length<N[i])return;
   if(L.length**N[i]<best){v=i;J=L;best=L.length**N[i];}
  }
  const stop=new Set([...excluded,...by[v]]);
  function choose(k,q,n){
   if(!q){go(stop,n);return;}
   for(let i=k;i<=J.length-q;i++)if(R[J[i]].I.every(j=>n[j]>0)){
    const u=n.slice();R[J[i]].I.forEach(j=>u[j]--);use.push(J[i]);choose(i+1,q-1,u);use.pop();}
  }
  choose(0,N[v],N);
 }
 go(new Set([i,j]),need);return [objects,words];
}
if(!ok(Y.map(row)))throw Error("center words");
for(const [cap,y,c,n] of [[8555,7544,10,0],[8555,7708,30,2],[8063,7544,2,0],[8063,7708,6,0],[8064,7708,12,1]])
 if(enumerate(cap,y).join()!==[c,n].join())throw Error("enumeration");
const sqrt=n=>{let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y;}};
for(const [r,j,c,x0,y0] of [[297n,4915n,65n,12075030n,12802201n],[1227n,1229n,52n,12225819n,12640733n]]){
 const U=6144n*2124n+j,V=6145n,N=U*V;
 const m=a.map(v=>{let z=BigInt(v),d=(j*z-4n*r+6144n)%6144n;return (z*N-d)/4n;});
 const P=Y.map((y,i)=>BigInt(y/4)*N+(i===1?c:0n)),P1=P[1],H=4n*1927n*2124n*P1;
 if(x0*y0!==P1||sqrt(H)**2n===H||y0*y0*1927n>=2124n*P1||new Set(P).size!==14)throw Error("seed");
 const words=P.map(p=>[...m,...m.map(q=>q+12n)].reduce((s,b,i)=>s|(Number(p/b%2n)<<i),0));
 if(!ok(words))throw Error("physical distances");
}
```

The two Pell progressions need not agree at the same T. The result is a new physical bank on the original root sequence, not a synchronization theorem or a Collatz descent argument.
