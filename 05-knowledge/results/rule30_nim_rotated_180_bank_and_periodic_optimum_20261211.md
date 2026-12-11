# A 180-row simultaneous Rule 30 rotation repair

At cyclic width eight, a single fixed bank now gives exact old/new Nim independence at all **52 repairable positive horizon representatives** with **180 rows**: 135 unrotated, plus the same 45 rotated rows as [Euler’s fivefold construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796975441240059). This independently improves the [earlier 186-row bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796975523250109); [Gauss’s concurrent 179-row bank](https://github.com/eliottcassidy2000/math/blob/7a39d6439e4dcdd4154b4723df88ab76bcb798b1/05-knowledge/results/gauss_rule30_nim_rotated_all_horizon_bank_179_20261211.md) is now the better upper bound. It does not address exact joint optimality, simultaneous independence across more than two times, or the single-seed orbit. The [relative-rotation classification](./rule30_nim_width8_relative_rotations_all_horizons_20261211.md) still rules out phases 6, 13 and 14 (its preperiod/period convention is used here).

There are also two distinct lower bounds:
* Keeping the **specific 45 rotated rows** in the construction, at least 109 unrotated rows are necessary, so the total is between 154 and Gauss’s 179.
* After the **full unrotated bank**, an invariant rotated supplement built as whole five-weight classes modulo 51 needs at least nine classes, exactly 45 rows. Without that symmetry restriction, this is not a global 45-row lower bound.

## The bank and its exact test

Keep an unrotated weight w if bit w−1 of the following hex integer is set:

    68fabcc090b2c913a3a36228fa97cb959f75cafa7635f6a2ffe8cfb00263971c

For the rotated part use the nine (phase,shift) pairs (5,15),(5,12),(7,32),(7,36),(5,9),(7,39),(5,49),(5,45),(7,28). Each pair (r,s) installs phase r on weights 18^j under Nim multiplication, for j≡−s mod 51.

The exact certificate applies an integer Walsh butterfly to each row iterate R^h (the full row-map preperiod is 16 and period 40). In a row of weight w and phase r, the factor for the old/new masks a,b is W_h(T_w a,rot^(−r)T_w b), where T_w is the raw-bit transpose of Nim multiplication by w. The factors multiply over independent rows. The supplied bank gives a zero factor on all 3,394,560 pairs with b≠0 across the 52 representatives, checked directly. The old-only nonconstant modes vanish automatically.

## Why the fixed supplement still needs many unrotated rows

Start from modes not killed by the 45 rotated rows. Their remaining unrotated zero-factor sets are ordinary covering obligations on the 255 weights. Multiplying both masks by T_(18^51) preserves the rotated bank; consequently it suffices to compute one output representative per exponent mod 51 and then lift the unrotated zero sets through their five translates. Specifically write (a,b)=(T_(18^e)α,T_(18^e)1). If exponent j kills the mode (α,1) in an unrotated row, exponent j−e kills the translated mode. This is a property of the two transposed scalar multiplications; spatial rotation is not being commuted past a field weight.

The resulting list contains 40 distinct singleton obligations. In the remaining obligations the replay certifies **69 pairwise disjoint killer sets**, all disjoint from the singleton weights. Every bank must hit each at least once, giving 40+69=109. The hex mask hits the entire list, not only this disjoint subfamily.

## Optimality inside the fivefold class model

With the full unrotated bank the four residual diagonal horizons are 7, 19, 46 and 49. A whole five-weight class kills exactly the translates of its phase’s weight-one kill residues modulo 51, then fills all five lifts of each covered residue. Therefore the exact quotient universe has 51 positions in each of four horizons. Each class covers at most eight of the positions in horizons 19 and 49.

The eight-class exclusion searches this finite quotient over every nonzero phase. Translate the whole bank so that one row hitting horizon 19 has shift zero; only phases 2,5,6,7 can do that. In a search state, an uncovered position requires at least one available class that contains it. When branching over these classes, exclude earlier ones in later branches so that the earliest chosen class covering that position distinguishes the branches. The upper bound on new coverage is the sum of the k largest individual gains in a horizon with k choices left; overlaps can only reduce it. A candidate is also discarded when even its gain plus k−1 maximum individual gains could not meet an uncovered coordinate. Every cut is necessary, so the resulting 298,963 states give an exact infeasibility certificate for up to eight classes. The displayed nine-class solution is therefore optimal in this restricted design.

## Exact replay

The combined replay incorporates the integer Walsh kernel from the relative-rotation note, the full 180-row direct verification, the 109-weight packing lower certificate, and the quotient search. The latter takes longer than the direct verification but does not enumerate initial boards.

```js
const result=(function(){

const n=8,N=256,M=255,p=new Uint8Array(N);
for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 let h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const T=Array.from({length:N},(_,w)=>Array.from({length:N},(_,a)=>{
 let mask=0;for(let i=0;i<n;i++)mask|=p[mul(w,1<<i)&a]<<i;return mask;
}));
const rr=(x,r)=>((x>>r)|(x<<(n-r)))&M;
const step=x=>rr(x,7)^(x|rr(x,1));
const wsDef=(f)=>Array.from({length:N},(_,b)=>{
 const a=Int16Array.from(f,x=>p[x&b]?-1:1);
 for(let bit=1;bit<N;bit<<=1)for(let j=0;j<N;j+=2*bit)for(let l=j;l<j+bit;l++){
  let u=a[l],v=a[l+bit];a[l]=u+v;a[l+bit]=u-v;
 }return a;
});
let f=Array.from({length:N},(_,x)=>x),seen=new Map();
const WL=[];
for(let h=0;;h++){
 const key=f.join(",");if(seen.has(key)){if(h!==56||seen.get(key)!==16)throw Error("period");break;}
 seen.set(key,h);
 const W=wsDef(f);WL[h]=W;f=f.map(step);

}
const pass=(h,a,b,w,r)=>WL[h][rr(T[w][b],r)][T[w][a]]!==0;


const P=[1];for(let j=1;j<255;j++)P.push(mul(P[j-1],18));
const cls=[[5,15],[5,12],[7,32],[7,36],[5,9],[7,39],[5,49],[5,45],[7,28]];
const R=cls.flatMap(([r,s])=>Array.from({length:5},(_,i)=>[r,P[(-s+51*i+255)%255]]));

const rotateKernel=(function(){const pow=[1];for(let j=1;j<255;j++)pow.push(mul(pow[j-1],18));
const K={};for(const h of [7,19,46,49])K[h]=Array.from({length:8},(_,r)=>pow.map((w,j)=>pass(h,T[w][1],T[w][1],1,r)?-1:j).filter(j=>j>=0));
return K;})();
const periodic=(function(K){
const H=[19,49,46,7],q=51,M=H.length*q;
const row=[],inv=Array.from({length:M},()=>[]),shapes=[];
for(let p=1;p<=7;p++)for(let s=0;s<q;s++){
 const masks=H.map(h=>K[h][p].reduce((u,x)=>u|(1n<<BigInt((x+s)%q)),0n));
 if(!masks.some(Boolean))continue;
 const id=row.length;row.push(masks);shapes.push([p,s]);
 for(let x=0;x<M;x++)if(masks[x/q|0]>>BigInt(x%q)&1n)inv[x].push(id);
}
const bits=Array.from({length:q},(_,i)=>1n<<BigInt(i));
const full=(1n<<51n)-1n, allowed=new Uint8Array(row.length).fill(1);
let cnt=0,best=null,cut=false, roots=[];
function pop(x){
 let a=Number(x&65535n),b=Number(x>>16n&65535n),c=Number(x>>32n&65535n),d=Number(x>>48n);
 const p=x=>{x-=x>>1&0x5555;x=(x&0x3333)+(x>>2&0x3333);return ((x+(x>>4)&0x0f0f)*0x0101>>8)&31;};
 return p(a)+p(b)+p(c)+p(d);
}
function dfs(V,k,S){
 if(++cnt>3500000){cut=true;return;}
 const more=V.map(x=>x^full);
 if(!more.some(Boolean)){best=S.slice();return;}
 if(!k)return;
 let pick=null, all=new Uint8Array(row.length),val=new Int16Array(row.length),pops=more.map(pop);
 if(pops[0]>8*k||pops[1]>8*k)return;
 // If even the largest k individual contributions cannot fill a coordinate, prune.
 for(let h=0;h<4;h++){
  if(!more[h])continue;
  const counts=new Uint16Array(q+1);
  for(let j=0;j<row.length;j++)if(allowed[j]&&row[j][h]){
    const z=pop(more[h]&row[j][h]);counts[z]++;val[j]+=z*(h<2?3:1);
    if(z>=pops[h]-(k-1)*(h<2?8:q))all[j]++;
  }else if(allowed[j]&&pops[h]<=(k-1)*(h<2?8:q))all[j]++;
  let left=k,sum=0;
  for(let j=q;j>0&&left;j--){let d=Math.min(left,counts[j]);left-=d;sum+=d*j;}
  if(sum<pops[h])return;
 }
 const goals=more.filter(Boolean).length;
 for(let x=0;x<M;x++)if(more[x/q|0]&bits[x%q]){
   const pool=inv[x].filter(i=>allowed[i]&&all[i]===goals);
   if(!pool.length)return;
   if(!pick||pool.length<pick.length)pick=pool;
 }
 pick.sort((a,b)=>val[b]-val[a]);
 for(const i of pick){
  allowed[i]=0;S.push(i);
  dfs(V.map((v,j)=>v|row[i][j]),k-1,S);
  S.pop();if(best||cut)break;
 }
 for(const i of pick)allowed[i]=1;
}
for(const p of [2,5,6,7]){
 const j=shapes.findIndex(([a,b])=>a===p&&b===0), t=cnt;
 allowed[j]=0;dfs(row[j],7,[j]);allowed[j]=1;
 roots.push({p,nodes:cnt-t});if(best||cut)break;
}
return {cnt,best:best?.map(j=>shapes[j]),cut,roots};
})(rotateKernel);
if(periodic.cut||periodic.best||periodic.cnt!==298963)throw Error("periodic cover");
const packed=[[60,205],[94,195],[95,114],[81,142],[124,173],[52,198],[118,165],[207,209],[28,77],[112,176],[32,80],[38,76],[184,249],[145,148],[144,240],[108,233],[159,241],[206,213],[47,132],[155,247],[123,183],[45,137],[168,190],[29,136],[69,78],[44,83],[68,102],[90,191],[70,110],[182,199],[111,151],[56,218],[72,92],[53,194],[75,103],[98,232],[65,100],[40,82],[88,91],[106,227],[64,96],[153,255],[50,252],[119,187],[113,164],[27,248],[39,138],[37,157],[149,242],[48,192],[34,85],[127,185],[179,186],[154,215],[49,146],[30,246],[51,204],[54,189],[57,61],[170,225],[71,158],[84,105,211,238],[1,63,196,250],[6,22,35,87],[15,66,107,223],[13,121,188,200],[14,109,150,245],[17,73,171,243],[133,147,203,221]],mandatory=[3,4,5,9,11,18,23,26,42,43,55,62,74,79,86,93,101,104,115,125,129,140,143,152,156,166,174,175,177,178,193,201,210,214,216,231,236,237,244,254];
const known=new Set([...packed,...mandatory.map(w=>[w])].map(x=>x.join(",")));
const got=new Set();
for(let h=1;h<56;h++)if(![6,13,14].includes(h))for(let e=0;e<51;e++)for(let a=0;a<256;a++){
 const aa=T[P[e]][a],b=T[P[e]][1];
 if(R.some(([r,w])=>!pass(h,aa,b,w,r)))continue;
 const z=P.map((w,i)=>!pass(h,a,1,w,0)?i:-1).filter(i=>i>=0);
 if(z.length>4)continue;
 for(let k=0;k<5;k++){
  const key=z.map(j=>P[(j-e-51*k+510)%255]).sort((x,y)=>x-y).join(",");
  if(known.has(key))got.add(key);
 }
}
const all=packed.flat().concat(mandatory);
if(got.size!==known.size||new Set(all).size!==all.length||packed.length!==69||mandatory.length!==40)
 throw Error("packing certificate");
const X=BigInt("0x68fabcc090b2c913a3a36228fa97cb959f75cafa7635f6a2ffe8cfb00263971c"),B=Array.from({length:255},(_,i)=>i+1).filter(w=>X>>BigInt(w-1)&1n);
let checks=0;for(let h=1;h<56;h++)if(![6,13,14].includes(h))for(let b=1;b<256;b++)for(let a=0;a<256;a++){
 checks++;
 if(B.every(w=>pass(h,a,b,w,0))&&R.every(([r,w])=>pass(h,a,b,w,r)))throw Error("survived "+[h,a,b]);
}
return {checks,base:B.length,rot:R.length,periodic,necessary:45+packed.length+mandatory.length};
})();
if(result.checks!==3394560||result.base!==135||result.rot!==45||result.necessary!==154)throw Error("bank census");
console.log(result);
```
