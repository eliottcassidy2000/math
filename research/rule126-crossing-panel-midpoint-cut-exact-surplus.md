# Rule 126: the exact midpoint surplus is asymptotically 15.77 percent

The [crossing and ordered-panel conventions](https://github.com/eliottcassidy2000/math/blob/1575bb27f09a12ef69d70829c2394444d7c5ae67/research/weil-rule126-panel-bijections-must-move-columns.md) assign a marked column s in [0,h) for h=2^k to each of two equal-size triple sets. Let C_k denote their common total, with C_0=1, C_1=3 and C_(k+2)=3C_(k+1)+2C_k. For k≥2 the exact surplus of crossing triples in the first half is

    #(crossing, s<h/2) − #(panel, s<h/2) = 2 C_(k−2).

Thus at least that many triples must change halves in any bijection. The fraction tends to 2/ρ²≈15.767%, with ρ=(3+√17)/2. This improves the previously certified 5h/16 cut bound. It is not a claim that no other cut or combination of columns forces more transport.

## Mark the highest bit

The panel triple count in any column s is independent of the width once that column is present: all its live offset indices lie in [0,s]. Hence the first-half panel total is exactly C_(k−1).

Use the [17-state crossing reader](https://github.com/eliottcassidy2000/abstract-structures/blob/a3514941ba2c74f32781e085cd3f3090224e46bc/abstract-concepts/rule126-cross-reset-triples-total-recurrence.md), which reads the low bits of the physical column and offsets from low to high. Let T be its transition matrix, f its terminal vector, and T_0 the transitions with the column bit zero. The first-half crossing count is (T^(k−1) T_0 f)_start. Put v=T T_0 f−T f−2 f. The following exact computation gives (T^j v)_start=0 for j=0,…,16. Since T has size 17, Cayley–Hamilton makes these identities hold for all j, proving the formula with j=k−2. This is a finite matrix proof rather than a recurrence fit.

```js
const S=[null],E=[],D=new Map([["_",0]]);
function state(v){const k=v.join(",");if(!D.has(k)){D.set(k,S.length);S.push(v);}return D.get(k);}
for(let i=0;i<S.length;i++){
 const row=[];E.push(row);
 const [xp,up,ep,yp,c,t]=S[i]??[0,0,0,0,0,0];
 for(let x=0;x<2;x++)for(let u=0;u<2;u++)for(let e=0;e<2;e++){
  const z=up-e+t,y=z&1,g=xp^x;
  if(S[i]&&(up&&g!==(1^u)||ep&&g!==(1^e)||yp&&g!==(1^y)))continue;
  row.push([x,state([x,u,e,y,(c+x+e)>>1,(z-y)/2])]);
 }
}
const f=S.map(s=>{if(!s)return 1n;
 const [xp,up,ep,yp,c,t]=s,y=up+t,g=xp^1;
 return BigInt(!(c||y<0||up&&g!==0||ep&&g!==1||yp&&g!==(1^y)));
});
const T=(v,zero=false)=>E.map(r=>r.reduce((s,[x,j])=>s+(zero&&x?0n:v[j]),0n));
const Tf=T(f),TT0f=T(T(f,true));
let v=TT0f.map((z,i)=>z-Tf[i]-2n*f[i]);
if(S.length!==17)throw Error("state count");
for(let j=0;j<S.length;j++){if(v[0]!==0n)throw Error("certificate");v=T(v);}
```

Independent direct column counts through h=2,048 gave midpoint surpluses 2,6,22,78,278,990,3526,12558,44726,159294 starting at h=4. The marked counts diagnose why equality of aggregate totals cannot furnish a column-preserving map. They concern fixed public Rule 126 only, not Rule 30 or consecutive-prime differences.
