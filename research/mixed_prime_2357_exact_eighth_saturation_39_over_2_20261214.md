# The exact eighth-grid saturation cutoff for sheets 2,3,5,7 is 39/2

Every eighth-grid cost from **156/8 = 39/2** onward occurs, but **155/8 does not occur**. Here cost always means the normalized *minimum* padded degree, not a larger padded version of the same trade. This is an exact finite result about this four-sheet bank.

## Upper certificate: bridge the one remaining hole

The signed-star replay for the [earlier 43/2 runway](https://github.com/eliottcassidy2000/math/blob/47cb7466e1cd089067fa97c96adc54bc776c831d/research/mixed_prime_2357_saturation_from_43_over_2_20261214.md), started instead at numerator 156, misses just 171 among the next 88 consecutive eighth-grid numerators. At 171/8 use
```
−B − 2 T₂ B − T₂T₃ B + T₅ B + T₇ B,
```
where T_p shifts one level and multiplies by p. [Ramanujan independently supplied a different 171/8 witness](https://github.com/eliottcassidy2000/math/blob/266bf023a8a534f063db1f4f4741b2eedc4e5cd8/research/ramanujan_mixed_prime_eighth_saturation_45_quarter_20261214.md). Use these 88 representatives at address 1 and an integer checkerboard at address 11 to lift by 88 numerator units (11 whole H). Since the exact norm is block-additive, the result is a certificate for every later target, without evaluating common padding.

## Why 155/8 is a complete finite test

A reduced denominator eight requires all four axes high in some block: any binary factor strips, leaving denominator at most four. The least nontrivial prime-free address is 11, and a block with a high 7-slice costs at least 7 times its address, so the eighth comes from address 1. Nor can a second block accompany it at K=155/8: the [first-eighth bound](https://github.com/eliottcassidy2000/math/blob/ad9e239ced7da548a23ff11646fcf3daaef1ec7e/research/mixed_prime_first_eighth_all_banks_133_over_8_20261214.md) is 133/8 and any second block costs at least 11.

Write the 7-slices as X,−X−D,D, with no higher slice since 49>K. The 7-direction bill alone is L(X)+L(D), where L = absolute mass divided by eight. If D is high in a direction p, a jointly high 7,p subslice has four sites of absolute magnitude at least 7p, and its matching cancellation across p doubles that, giving L(D)≥7p. Thus D is not high in 3 or 5.

**Extra budget step beyond the previous census.** If D were high in 2, then L(D)≥14 and L(X)≤43/8. But X must contain both a high 3- and a high 5-direction. If a high 5-slice of X meets a high 3-site, the weight there is divisible by 15; balancing on the remaining axis then across 3 gives L(X)≥60/8, already impossible (even before requiring cancellation off that 5-slice). Otherwise that high 5-slice is supported only at 3-levels 0,1. Its mass and matching cancellation along 5 cost at least 5, entirely in those low 3-fibers. A nonempty high 3-slice has absolute mass at least 4·3, costing another 3/2 in disjoint fibers. Therefore L(X)≥13/2, again impossible. So D is binary on every old axis, and is ±7 times its unit checkerboard, since L(X)≥5 would leave room for at most one 7 in its amplitude.

After choosing the global sign, L(X)≤99/8. Its dimensions are 5×4×3 by the individual prime-power mass bounds. The [rectangular-prefix encoding](https://github.com/eliottcassidy2000/math/blob/cc21f060d2ac0e938870e25bd6870e17ad24886a/research/mixed_prime_eighth_six_levels_and_twin_sheet_signature_20261214.md) makes each coefficient divisible by the product of the three indicated prime powers and bounds its absolute value by 99/8 using the eight complementary boxes. A prefix at a last axis coordinate vanishes by balance. Inverting the prefix array by discrete differences is unique. An axis has a high entry if and only if some nonzero rectangular prefix has positive exponent index in that axis: on an entirely binary axis the prefix vanishes from index one onwards, and the converse follows by differencing. The replay prunes when the remaining coefficients cannot supply all three high axes, and charges final cell magnitudes as soon as their last incident coefficient is chosen. These are necessary tests, so no solution is discarded.

Exactly 2,352 companions pass that mass-and-axis screen. The counted offsets in sixteenths from 7 are 154,166,174,178,186,190,194 with counts 1,4,4,1,4,2,3 up to sign. Offset 198 would give 155/8, but never occurs. This proves the exact last gap.

## Replays

The first replay verifies the upper runway and the separate bridge, the second the exhaustive lower screen.

```js
{
const P=[2,3,5,7], best=Array.from({length:8},()=>[Infinity]);
const seeds=new Set(), wit=new Map(); const take=(c,W)=>{
 let Z=8*W.reduce((u,v)=>u+Math.abs(v),0);
 for(let bits=0;bits<16;bits++){
  let a=0,b=0,u=0;
  for(let i=0;i<4;i++)if((bits>>i)&1){const w=W[i];u+=w;a=Math.max(a,w);b=Math.max(b,-w);}
  Z+=Math.max(c+u+2*b,-c-u+2*a);
 }
 if(Z%2)throw Error("bad parity");
 seeds.add(Z/2); if(!wit.has(Z/2))wit.set(Z/2,[c,W.slice()]); const k=(Z/2)%8;if(Z/2<best[k][0])best[k]=[Z/2,c,W.slice()];
};
function go(W){if(W.length===4){for(let c=-25;c<=25;c++)take(c,W);return;}
 for(let j=-3;j<=3;j++)go([...W,j*P[W.length]]);}
go([]);

 const z=Array.from({length:88},(_,i)=>156+i).filter(j=>!seeds.has(j));
 if(z.join()!=="171")throw Error(z);
}
{
const P=[2,3,5,7], V=81, data=[];
for(let B=0;B<16;B++){
 const out=[];
 for(let m=0;m<16;m++){
  const y=P.map((_,k)=> m>>k&1),x=y.map((v,k)=>v+(B>>k&1));
  const s=y.reduce((a,v)=>a+v,0)%2?-1:1;
  const idx=x.reduce((a,v)=>a*3+v,0);
  out.push({s,idx,y});
 }
 data.push(out);
}
function price(cubes){
 let a=new Int16Array(648);
 for(const [B,w] of cubes)for(const {s,idx,y} of data[B])for(let k=0;k<4;k++)a[idx*8+2*k+y[k]]+=w*s;
 let S=0;for(let i=0;i<V;i++){
  let M=0;for(let k=0;k<4;k++)M=Math.max(M,Math.abs(a[i*8+k*2])+Math.abs(a[i*8+k*2+1]));S+=M;
 }return S/2;
}

 const at171=price([[0,-1],[1,-4],[3,-6],[4,5],[8,7]]);
 if(at171!==171)throw Error(at171);
}

```

```js

const P=[2,3,5], sz=[5,4,3], str=[1,5,20], N=60, cap=99;
const coord=Array.from({length:N},(_,i)=>str.map((u,j)=>Math.floor(i/u)%sz[j]));
const terms=[];
for(let i=0;i<N;i++){
  const e=coord[i], w=e.reduce((m,v,j)=>m*P[j]**v,1);
  if(e.some((v,j)=>v===sz[j]-1)||8*w>cap)continue;
  const sites=[];
  for(let mask=0;mask<8;mask++){
    let k=i,s=w;
    for(let j=0;j<3;j++)if(mask>>j&1){k+=str[j];s=-s;}
    sites.push([k,s]);
  }
  terms.push({w,sites,h:e.reduce((m,k,j)=>m|(k>0?1<<j:0),0)});
}
terms.sort((a,b)=>b.w-a.w);
const X=new Int32Array(N), Rs=[7], hist=Rs.map(()=>({}));
const B=Rs.map(r=>coord.map(c=>c.every(v=>v<2)?r*(-1)**(c[0]+c[1]+c[2]):0));
let boxes=0, high=0;
function norm(j){
  const Y=B[j], r=Rs[j], A=[X,Y.map((y,i)=>-X[i]-y),Y];
  let s=0;
  for(let i=0;i<N;i++)for(let l=0;l<3;l++){
    const v=A[l][i]; let a=0;
    for(let k=0;k<l;k++)a+=A[k][i];
    let m=Math.abs(a)+Math.abs(a+v);
    for(let k=0;k<3;k++){
      let b=0;
      for(let h=1;h<=coord[i][k];h++)b+=A[l][i-h*str[k]];
      m=Math.max(m,Math.abs(b)+Math.abs(b+v));
    }
    s+=m;
    if(s>16*r+198)return;
  }
  const offset=s-16*r;
  if(offset%4===2)hist[j][offset]=(hist[j][offset]||0)+1;
}

const suffix=[...new Array(terms.length).fill(0),0],last=new Int32Array(N),final=terms.map(()=>[]);
last.fill(-1);
for(let i=terms.length-1;i>=0;i--)suffix[i]=suffix[i+1]|terms[i].h;
terms.forEach((v,i)=>v.sites.forEach(([j])=>{last[j]=i;}));
for(let j=0;j<N;j++)if(last[j]>=0)final[last[j]].push(j);
function dfs(i,active,paid){
 if((active|suffix[i])!==7)return;
 if(i===terms.length){
    boxes++;high++;norm(0);return;
 }
 const {w,sites,h}=terms[i],lim=Math.floor(cap/(8*w));
 for(const [j,v] of sites)X[j]-=lim*v;
 for(let c=-lim;c<=lim;c++){
   let l=paid;
   for(const j of final[i])l+=Math.abs(X[j]);
   if(l<=cap)dfs(i+1,c?active|h:active,l);
   for(const [j,v] of sites)X[j]+=v;
 }
 for(const [j,v] of sites)X[j]-=(lim+1)*v;
}
dfs(0,0,0);

if(high!==2352||hist[0][198]||JSON.stringify(hist)!=='[{"154":1,"166":4,"174":4,"178":1,"186":4,"190":2,"194":3}]')throw Error(JSON.stringify({high,hist}));

```
