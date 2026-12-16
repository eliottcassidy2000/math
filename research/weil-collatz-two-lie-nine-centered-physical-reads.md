# Nine fresh centered products turn the closed reserve into a two-error bank

Keep the exact [fourteen literal queries](https://github.com/eliottcassidy2000/math/blob/bd555e9a396179bd98dc65de32197da9aa2bdcb4/research/collatz-moving-ratio-square-divisor-targets.md) and the [three-query XOR reserve](https://github.com/eliottcassidy2000/math/blob/18d4afc1191034c91f6f56f926b3ed3d73d7a973/research/collatz-physical-reserve-price-zero-all-twenty.md) fixed. For fixed two-error identification of the twenty named rows, in the menu of fresh literal centered products `(y/4)v · R` for positive multiples of 4 with `(y/4)v ≤ R`, the exact additional cost is **9**. Thus 26 fixed reads suffice with this pinned scaffold and restricted menu. This is not an adaptive lower bound, nor a lower bound with noncentered reads or other factorizations admitted.

Nine phases: (236,516,3948,4264,4464,4888,4956,5084,6192). At 6192 the base product is off-center (offset −387), so the centered product is a different fresh read.

The reserve partitions the rows into four classes. It adds 2 to the distance across classes and zero within a class. After the seventeen pinned reads the only constraints are eleven named pairs; nine lack two differences and two lack one. Every candidate query contributes a bitmask on these pairs. The exact state holds the set of pairs separated at least once and the set separated at least twice (restricted to those that need two). Truncating at these thresholds preserves all future distinctions relevant to fixed two-error decoding. The multiplicity of each mask is the number of distinct physical products with that mask, and at most two per mask can be useful. If rereading the *same* product were allowed, the relaxed optimum would drop to eight. That relaxation is a lower bound, not a legal design.

```js
function go(free=false){
const a=[164,184,84,124,94,144,104,129,59,64],v=6144n*1373n+1n,R=2124n*v-895n,N=v*R;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(c=>(BigInt(c)*N-mod(BigInt(c)*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const W=(y,c=0)=>m.reduce((w,d,h)=>w|Number((BigInt(y)*N/4n+BigInt(c))/d&1n)<<h,0);
const data=[[3612,0],[4032,0],[5704,0],[6016,-376],[6136,0],[6192,-387],[7176,0],[7224,0],[7316,0],[7316,-165],[7488,0],[7544,0],[7708,0],[7708,25]];
const res=[2944,1472,1516];const bit=(u,i,j)=>((u>>i)^(u>>j))&1;
const S=[];for(let y=4;BigInt(y/4)*v<=R;y+=4)if(!data.some(([z,c])=>y===z&&c===0)&&(free||!res.includes(y)))S.push([y,W(y)]);
let out=[];for(let flag of [0,1]){
let old=data.map(([y,c])=>W(y,c));if(flag)old.push(...res.map(y=>W(y)));
let A=[];for(let i=0;i<20;i++)for(let j=0;j<i;j++){
 let d=5-old.reduce((r,x)=>r+bit(x,i,j),0);if(d>0)A.push([i,j,d]);
}
let options=S.map(([y,w])=>[y,A.reduce((u,[i,j],k)=>u|(bit(w,i,j)<<k),0)]);
out.push({flag,A,options:options.length,masks:new Set(options.map(x=>x[1])).size,optionsAll:options});
}
return out
}
const {A,optionsAll:S}=go()[1];
const F=(1<<A.length)-1,D=A.reduce((s,a,k)=>s|((a[2]===2)<<k),0);
function solve(relax){
 const by=new Map();
 for(const [y,b] of S)if(b){if(!by.has(b))by.set(b,[]);by.get(b).push(y);}
 let Q=new Map([[0,[]]]);
 for(const [b,ys] of by){
  const choices=relax?[ys[0],ys[0]]:ys.slice(0,2);
  const T=new Map(Q);
  for(const [k,L] of Q){
   let one=k&F,two=k>>A.length;
   for(let j=0;j<choices.length;j++){
    const t=two|(one&b&D),u=one|b;
    if(t===two&&u===one)break;
    const z=u|(t<<A.length),old=T.get(z);
    if(!old||old.length>L.length+j+1)T.set(z,[...L,...choices.slice(0,j+1)]);
    one=u;two=t;
   }
  }
  Q=T;
 }
 return Q.get(F|(D<<A.length));
}
const answer=[236,516,3948,4264,4464,4888,4956,5084,6192];
if(A.length!==11||D!==1007||S.length!==2110||
 solve(false).length!==9||solve(true).length!==8||
 !A.every((p,i)=>answer.filter(y=>S.some(([z,b])=>y===z&&(b>>i&1))).length>=p[2]))
 throw Error('distance-five cover');
```

## Without a pinned reserve, the full square saves one read

The [phase-7708 bank](https://github.com/eliottcassidy2000/math/blob/da2977df624b0c0750eeb60fbe0a8aa8bedfbb0b/research/collatz-physical-two-error-bank-sharp-centered-repair.md) has just one available centered product sharing twin 129 with another twin. The literal square admits phases through 8492. At 8256 the product `(2064v)R` shares twin 129 with twin 64; 6192 shares twin 129 with twin 144. The exact number of fresh centered products without a reserve requirement is **ten**, making 24 total. The replay checks all deficient pairs, not only twins.

For the lower bound, all ten twins still require two additional distinctions each. At most two twins are distinguished by one product in this menu, with only one exception: 8064 distinguishes three. Nine distinct products therefore supply at most nineteen distinctions, short of twenty. This argument does not include displaced products.

```js
const {A,optionsAll:B}=go(true)[0];
const ten=[6192,8256,3776,4956,2392,3312,3948,5828,4264,5084];
const bank=new Map(B);
const twins=A.reduce((s,[i,j,d],k)=>{
 if(i-j!==10)return s;
 if(d!==2)throw Error('initial twin distance');
 return s|(1<<k);
},0);
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
if(pc(twins)!==10||B.some(([y,w])=>pc(w&twins)>3)||
   B.filter(([y,w])=>pc(w&twins)>2).map(([y])=>y).join()!=='8064'||
   new Set(ten).size!==10||ten.some(y=>!bank.has(y))||
   A.some((p,k)=>ten.filter(y=>bank.get(y)>>k&1).length<p[2]))
 throw Error('wide-square two-error budget');
```
