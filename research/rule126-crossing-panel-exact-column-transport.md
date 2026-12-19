# The exact Rule 126 column-transport minimum

Let h=2^k, and mark each crossing triple by its physical column offset s in [0,h), as in the [six-coordinate crossing reader](https://github.com/eliottcassidy2000/math/blob/4c5bc018884eb5f88f473d11fac6162651ddc310/research/rule126-crossing-column-six-dimensional-minimal-linear-reader.md). Compare with the ordered within-panel triple family on the same marked columns, including constant triples. Let C_k count either family, so C_0=1, C_1=3 and C_(k+2)=3C_(k+1)+2C_k. The minimum number of triples which must change their column under **any** bijection is, for k≥2,

    P_k = 2 C_(k−2) + 2 sum_{j=0}^{k−4} C_j ,

with an empty sum when k<4. For k=0,1 the minimum is zero. Dividing by C_k, the limiting fraction is

    2/ρ² + 2/[ρ³(ρ−1)] = 0.17495335837...,  ρ=(3+sqrt(17))/2.

This strengthens the [exact midpoint cut](https://github.com/eliottcassidy2000/math/blob/c8daeac042a744bf8156f392a4d438abd61ed6e0/research/rule126-crossing-panel-midpoint-cut-exact-surplus.md) from a 15.77% lower bound to the exact global column-change cost. The minimum concerns unrestricted bijections, not how many columns a specific recursive tiling map changes.

## A signed reader that classifies all column surplus signs

Use the same 17-state carry graph for both counts; only the terminal test changes. For a panel word the k observed bits give s; each of its offsets e,u,y occupies only k bits and y=2u−e. At the final boundary demand that the high y bit/carry is zero, and that the previous Gray check passes with high column bit zero and all high address bits zero. The carry for e+s is ignored in the panel case. The crossing case uses its original terminal. Thus their difference D(s) is computed with terminal vector delta=f_cross−f_panel and nonnegative bit-transition matrices T_0,T_1, read low bit first.

Here is the full sign certificate. For a high-bit prefix that starts 0, its suffix vector T_0 delta is componentwise nonnegative. For a high-bit prefix 11, one high 1 can be deleted without changing the value, because T_1² delta=T_1 delta. After these reductions, the only undecided words start with 10. At length two or three their values are nonpositive by direct boundary checks. At length at least four split by the first four high bits. The vectors for 1000,1001,1010 are componentwise nonpositive, while the vector for 1011 is componentwise nonnegative. These signs hold after all remaining low-bit transitions because the transition matrices have nonnegative entries. Zeros can be assigned to either sign class.

The positive mass over high prefix 0 is exactly 2C_(k−2), by the midpoint theorem. High prefix 11 contributes the same positive mass as the previous width's upper half by the deletion identity. The sole positive sector inside prefix 10 is 1011, contributing exactly 2C_(k−4): its low-first ending is 1101, and the terminal vector for this ending minus 2f_cross has zero start coordinate after applying (T_0+T_1)^j for each j=0,…,16. Cayley–Hamilton extends this to all j. Summing gives the stated P_k.

Any bijection can match at most the smaller of the two fiber sizes within a column. Conversely match that many arbitrarily, then send remaining source triples to remaining target triples; surplus and deficit columns are disjoint. The exact number of changes is therefore the summed positive mass, regardless of whether this transport is implemented by the [reversible tiling bijection](https://github.com/eliottcassidy2000/math/blob/a840e9a6bacf6eba5899a592128e11808d8aabca/research/cauchy-rule126-reversible-colored-strip-bijection.md).

## Standalone certificate

```js
const S=[null], E=[], keys=new Map([["_",0]]);
function id(t){const k=t.join(",");if(!keys.has(k)){keys.set(k,S.length);S.push(t);}return keys.get(k);}
for(let i=0;i<S.length;i++){
 const row=[];E.push(row);
 const [xp,up,ep,yp,C,D]=S[i]??[0,0,0,0,0,0];
 for(let x=0;x<2;x++)for(let u=0;u<2;u++)for(let e=0;e<2;e++){
  const z=up-e+D,y=z&1,G=xp^x;
  if(S[i]&&(up&&G!==(1^u)||ep&&G!==(1^e)||yp&&G!==(1^y)))continue;
  row.push([x,id([x,u,e,y,(C+x+e)>>1,(z-y)/2])]);
 }
}
const cross=S.map(s=>{if(!s)return 1n;
 const [x,u,e,y,C,D]=s,g=x^1,z=u+D;
 return BigInt(!(C||z<0||u&&g!==0||e&&g!==1||y&&g!==(1^z)));
});
const panel=S.map(s=>{if(!s)return 1n;
 const [x,u,e,y,C,D]=s;return BigInt(u+D===0&&(!(u||e||y)||x===1));
});
const delta=cross.map((x,i)=>x-panel[i]);
const T=(v,b)=>E.map(r=>r.reduce((z,[x,j])=>z+(b===undefined||b===x?v[j]:0n),0n));
const high=w=>[...w].reduce((v,b)=>T(v,+b),delta);
if(S.length!==17||high("11").some((x,i)=>x!==high("1")[i]))throw Error("fold");
for(const w of ["0","1011"])if(high(w).some(x=>x<0n))throw Error("positive");
for(const w of ["1000","1001","1010"])if(high(w).some(x=>x>0n))throw Error("negative");
for(const w of ["10","100","101"])if(high(w)[0]>0n)throw Error("short");
let v=high("1011").map((x,i)=>x-2n*cross[i]);
for(let j=0;j<17;j++){if(v[0])throw Error("band total");v=T(v);}
```

Independent direct masks through h=2,048 checked every column total and the aggregate minimum. This is a fixed public Rule 126 result, not a claim about the Rule 30 center or prime-gap dynamics.
