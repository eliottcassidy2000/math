# An exact pairwise energy for binary progression fills

The [31-site port test](https://github.com/eliottcassidy2000/math/blob/12dd2a1f808dcfa0fa949745d9746f5f1f364854/research/tournament-31-port-boundary-exact-signed-progression-fill.md) certifies integral signed fills, not positivity. This note replaces the last coefficient-by-coefficient positivity check by a **pairwise quadratic polynomial in the selected holes**. It applies to any odd Mersenne clock, including the remaining search below the [exclusion of 143 in the named reserve](https://github.com/eliottcassidy2000/math/blob/737f515c3659a9e96b14755b5df44952ffdcdf5c/research/heraclitus-named-steiner-143-excluded-by-eight-middle-clock-orbits.md).

In a rotated layer chart, each hole α in index i contributes an interval I_α of length 2^i terminating at its marked end, and a sign ε_α=(−1)^i. Put A=(N+2)/3. The [full wrap identity](https://github.com/eliottcassidy2000/math/blob/943903ca8541cafc2fcfad46ebd7623aa7b8702f/research/cauchy-odd-mersenne-every-rainbow-leave-cyclic-interval-proof.md), by linearity for any hole set, is

    R(s) = A − sum_α ε_α 1_(s in I_α),
    (2I+J)G = R,     K = sum_s G(s) = sum_s R(s)/(N+2).

If the signed fill is integral, each integer G(s) satisfies G(s)(G(s)−1)≥0 with equality exactly at 0 or 1. Thus the layer is binary exactly when

    E = sum_s G(s)(G(s)−1) = [sum_s R(s)^2 − (N+4) K^2 − 4K]/4 = 0.

The identity follows by expanding R=2G+K. Expanding the other expression for R gives

    sum_s R(s)^2
      = N A^2
        + sum_α (1−2A ε_α)|I_α|
        + 2 sum_(α<β) ε_α ε_β |I_α intersect I_β|.

For a fixed layer-count inventory K and the first-order term are known. The only position-dependent inputs are *pairwise* overlaps of named intervals; higher intersections are not needed. Summing E over all layers and clocks is exact after the integer-lifting test: every summand is nonnegative, and a total zero certifies a physical fill. This is a quadratic decision constraint for a fixed inventory, not merely a sufficient heuristic. Replacing physical positions with an unsigned layer histogram would discard precisely the pairwise overlap term.

## Why integrality must come first, and checks

A signed but nonbinary example can be made from a known perfect rainbow packing: add to its leave the three edges of any **unselected** progression whose edges are all covered. The remaining pair demand is still binary, and the unique signed integral solution subtracts that progression from the old packing. Its coefficient is now −1, contributing exactly 2 to the energy. By contrast adding the edges of a selected progression to the leave removes it honestly and contributes zero. A slipped single hole need not preserve integrality; the energy test must not be used in that case without separately establishing the integer lift.

The replay checked 4,500 charts at 7,31,127 sites. Of 2,250 integral charts, 225 contained the planted negative coefficient and precisely those had positive energy. This calculation does not establish a named-reserve placement at 140.

```js
let ints=0,pos=0,bad=0,all=0;
for(const m of [3,5,7]){const N=(1<<m)-1;for(let sample=0;sample<300;sample++){const mod=x=>(x%N+N)%N, holes=[];let p=sample%N;
for(let j=0;j<m;j++){p=mod(p+(1<<j));holes.push([j,p]);}
function chart(h,k){const S=(N+2)/3;
 const H=h.map(([j,h])=>{const i=(j-k+m)%m,t=mod(h*(1<<((m-k)%m)));return {i,mask:new Set(Array.from({length:1<<i},(_,s)=>mod(t-s)))}});
 const L=Array(N).fill(0);for(const {i,mask} of H)for(const s of mask)L[s]+=(-1)**i;
 const R=L.map(x=>S-x),K=R.reduce((x,y)=>x+y,0)/(N+2),G=R.map(r=>(r-K)/2);
 const sum2=N*S*S+H.reduce((acc,{i,mask})=>acc+mask.size*(1-2*S*(-1)**i),0)+H.reduce((a,x,i)=>a+2*H.slice(i+1).reduce((b,y)=>b+(-1)**(x.i+y.i)*[...x.mask].filter(v=>y.mask.has(v)).length,0),0);
 const E=(sum2-(N+4)*K*K-4*K)/4;
 if(Math.abs(E-G.reduce((x,v)=>x+v*(v-1),0))>1e-8)throw Error("energy identity");
 return {G,E};
}
const F=Array.from({length:m},(_,k)=>chart(holes,k).G);if(F.flat().some(x=>x!==0&&x!==1))throw Error("bad rainbow");
if(sample%4===1){const k=sample%m;holes[k][1]=mod(holes[k][1]+1);}else if(sample%4===2){
 const k=sample%m,j=(k+m-1)%m,z=F[k].findIndex(x=>x===1),end=mod(z*(1<<k));holes.push([j,end],[j,mod(end-(1<<j))],[k,end]);
}else if(sample%4===3){
 let found=false;for(let k=0;k<m&&!found;k++)for(let s=0;s<N&&!found;s++)if(!F[k][s]){const j=(k+m-1)%m,end=mod(s*(1<<k)), extra=[[j,end],[j,mod(end-(1<<j))],[k,end]];if(extra.every(([a,b])=>!holes.some(([c,d])=>a===c&&b===d))){holes.push(...extra);found=true;}}
 if(!found)throw Error('no alternative');
}else{
 const k=sample%m;holes.splice(k,1);
}
if(new Set(holes.map(x=>x.join())).size!==holes.length)throw Error("edge collision");
for(let k=0;k<m;k++){const {G,E}=chart(holes,k);all++;if(G.every(Number.isInteger)){ints++;if(E===0)pos++;else bad++;}}
}}
console.log({ints,pos,bad,all});
```
