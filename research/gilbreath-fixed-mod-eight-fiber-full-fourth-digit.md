# Full fourth-digit control without changing the third digit

The [reusable later-witness theorem](https://github.com/eliottcassidy2000/math/blob/df22fb406d80215bc29c9d0b0544a45bd39a33d5/research/gilbreath-fourth-bit-sharp-reusable-later-witnesses.md) is about a span of measured second differences. This note instead varies **one legal subset of frozen invisible edits**, keeping the final coefficient row fixed modulo eight, and studies the actual attainable modulo-sixteen rows.

At width 8, **no fiber** is full for any lone left-boundary mark (or the all-positive reference). The largest fiber has 24 members, not 32, at the central-blind mark. At width 16, the fiber above the **original reference row mod eight** is full for every single left-boundary mark and the positive reference: exactly 8,192 fourth-bit rows in each case, all obtained by edit subsets. At widths 32,64,128,256 this same fiber is full for every one of those marks even without switching any third-bit-active gates. For the all-positive reference, that last assertion holds at every dyadic width ≥32 by [the exact carry-two span](https://github.com/eliottcassidy2000/math/blob/bcf41757b1b73308f67c1b1f90a295d48bb8fcd4/research/heraclitus_gilbreath_two_highest_positive_carry_layers_exact_pools.md). The nonpositive all-width extension is not proved here.

## Why the absolute upper bound is the even interior

Use the positive-path gauge and write F(x) for the integer coefficient row after toggling the subset x of the original mod-four-invisible gates. Endpoints do not move because no such gate can touch them. Every singleton change is divisible by four, and all pair changes by eight. For gate height u≥2, the sum of the incoming integer coefficients is divisible by four in every reference: at height one the sum is ±2, at height two it is a signed sum of two such values, and later layers preserve the divisibility.

Consequently the sum of changes, divided by eight and taken modulo two, comes only from active height-one singletons; pair terms disappear in this read because their masks have even weight. The same bit is already computed from the mod-eight change divided by four, summed over **odd** source indices: the mask z^i(1+z)^u has odd intersection with the odd index set exactly when u=1. For u even all indices have one parity and the weight is even; for u odd greater than one each parity occurs an even number of times. Thus any two elements of the same mod-eight fiber differ in the fourth digit by an even interior mask. This bound works for arbitrary reference signs.

## Exact union of affine pieces, not just a rank test

Split the invisible gate set into A (single change nonzero mod eight) and Z (single change zero mod eight). Since all mixed terms vanish at that precision, the low response on A is a binary linear map. To keep the reference's low response, choose an active subset e in its kernel. After switching e into the reference, every Z gate remains individually invisible mod eight, and the simultaneous divided fourth-bit changes of arbitrary Z subsets are additive. Compute their span from the new downstream sums: keep each Z gate with S congruent to 4 mod 8. This gives a genuine affine space at that selected e, translated by the actual fourth-digit change of e. The union of these spaces, over the active kernel, is exactly the reference fiber.

At width 16 only the first 65 entries of a deterministic kernel scan are needed for any left-boundary mark. At the central-near B=9 case specifically, the two first affine pieces already cover the fiber, even though each has only 4,096 rows. This is why checking only one neutral bank does not answer reachability. At larger widths in the stated census e=0 alone suffices. At width 8 direct enumeration of all 512 invisible-toggle subsets gives the following exact maxima over the fibers:

| B | number of nonempty fibers | maximum fiber size |
|---|---:|---:|
| 0,1,3,7 | 16 | 16 |
| 2 | 16 | 16 |
| 4 | 32 | 12 |
| 5 | 4 | 24 |
| 6 | 16 | 8 |

This is still a frozen signed experiment. It does not say prime-gap perturbations realize the allowed edits or the wall at the initial prime.

## Replay

```js


const sub=(a,b)=>a>=0&&b>=0&&(a&b)===a;
function wt(x){let r=0;for(;x;x&=x-1)r++;return r;}
function rank(v){
  const p=[];let r=0;
  for(let x of v)while(x){
    const i=x.toString(2).length-1;
    if(p[i]) x^=p[i]; else {p[i]=x;r++;break;}
  }
  return r;
}
function gates(P,B){
  const a=[];
  for(let u=1;u<P-1;u++)for(let i=1;i<P-1-u;i++){
    const n=P-1-u;if(sub(i,n))continue;
    let m=0n;for(let j=0;j<=u;j++)if(sub(j,u))m|=1n<<BigInt(i+j);
    const active=Number(wt(i)+wt(n-i)-wt(n)===1)^Number(u<B&&sub(i,B-u));
    a.push({u,i,m,active});
  }return a;
}
function row(P,B,edits){
  const a=Array.from({length:P},(_,i)=>Array.from({length:P},(_,j)=>+(i===j)));
  for(let u=1;u<P;u++)for(let i=0;i<P-u;i++){
    const s=((u===B&&i===0)!==edits.some(g=>g.u===u&&g.i===i))?-1:1;
    a[i]=a[i].map((v,j)=>(s*(v+a[i+1][j])+32)&15);
  }
  return a[0];
}



function bank(P,B,base){
 const G=gates(P,B),A=G.filter(g=>g.active),Z=G.filter(g=>!g.active);
 const K=[],R=[];
 for(const [i,g] of A.entries()){let v=g.m,e=1n<<BigInt(i);while(v){const k=v.toString(2).length-1;if(R[k]){v^=R[k][0];e^=R[k][1]}else{R[k]=[v,e];break}}if(!v)K.push(e);}
 function affine(e){
  const edits=A.filter((g,j)=>(e>>BigInt(j))&1n);
  const v=row(P,B,[...base,...edits]),z=[];
  const f=row(P,B,base);
  let a=v.reduce((a,t,i)=>a|((((t-f[i])&15)>>3)<<i),0);
  let Y=[1],b=[];
  for(let n=0;n<P-1;n++){
   const u=P-1-n;
   if(n)Y=Array.from({length:n+1},(_,i)=>((Y[i]||0)+(Y[i-1]||0))&7);
   for(const g of Z)if(g.u===u&&(Y[g.i]&7)===4)z.push(Number(g.m));
   for(const g of [...base,...edits,{u:B,i:0}])if(g.u===u)Y[g.i]=(-Y[g.i])&7;
  }
  for(let w of z)while(w){const k=31-Math.clz32(w);if(b[k])w^=b[k];else{b[k]=w;break}}
  for(let k=b.length-1;k>=0;k--)if(b[k]&&((a>>k)&1))a^=b[k];
  return [a,b.filter(Boolean)];
 }
 const uniq=new Map,reach=new Set;
 for(let n=0;n<2**K.length;n++){
  let e=0n;for(let k=0;k<K.length;k++)if((n>>k)&1)e^=K[k];
  const [a,b]=affine(e),key=[a,...b].join();
  if(!uniq.has(key)){
   uniq.set(key,true);
   const f=[a];for(const w of b){const j=f.length;for(let i=0;i<j;i++)f.push(f[i]^w);}
   for(const v of f)reach.add(v);
  }
  if(reach.size===2**(P-3))return [B,base.length,n,uniq.size,reach.size];
 }
 return [B,base.length,2**K.length,uniq.size,reach.size];
}


function neutralRank(P,B){
 let S=[1],z=[];
 for(let n=0;n<=P-2;n++){
  const u=P-1-n;
  if(n)S=Array.from({length:n+1},(_,i)=>((S[i]||0)+(S[i-1]||0))&7);
  for(let i=1;i<n;i++)if((S[i]&7)===4){
   let b=0n;for(let j=u;;j=(j-1)&u){b|=1n<<BigInt(i+j);if(!j)break;}
   z.push(b);
  }
  if(B===u)S[0]=(-S[0])&7;
 }
 return rank(z);
}
for(const P of [32,64,128,256]){
 let bottom=P;for(let B=0;B<P;B++)bottom=Math.min(bottom,neutralRank(P,B));
 console.log([P,bottom]);if(bottom!==P-3)throw Error('passive rank '+P);
}
function fiber(P,B){
 const a=gates(P,B),f=new Map;
 for(let x=0;x<2**a.length;x++){
 const u=row(P,B,a.filter((g,j)=>(x>>j)&1));
 const l=u.map(v=>v&7).join(""),h=u.reduce((s,v,i)=>s^((v>>3)<<i),0);
 if(!f.has(l))f.set(l,new Map());
 const z=f.get(l);z.set(h,(z.get(h)||0)+1);
 }
 const hist={};
 for(const m of f.values()){
  const a=[...m.keys()];const k=[m.size,rank(a.map(x=>BigInt(x^a[0]))),[...new Set(m.values())].join(".")].join("/");
  hist[k]=(hist[k]||0)+1;
 }
 return [B,a.length,f.size,hist];
}

const expected=[[16,16],[16,16],[16,16],[16,16],[32,12],[4,24],[16,8],[16,16]];
for(let B=0;B<8;B++){
 const a=fiber(8,B),top=Math.max(...Object.keys(a[3]).map(k=>+k.split('/')[0]));
 if(a[2]!==expected[B][0]||top!==expected[B][1])throw a;
 console.log(a);
}
for(let B=0;B<16;B++){const a=bank(16,B,[]);if(a[4]!==8192)throw a;console.log(a);}

```
