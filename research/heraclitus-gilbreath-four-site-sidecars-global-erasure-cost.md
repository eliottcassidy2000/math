# The four-site sidecar gap survives the whole panel and one erasure

December 19, 2026. Keep the eight measured off-wall triangles, modulo-8 source residues, cap 36, and the wheel through 13. The supplementary measurements may be any two nonparity bits of the mod-8 colors in off-wall row nine, or XORs of those bits across arbitrary appends. There is no extra endpoint measurement. Cauchy's [startup comparison](https://github.com/eliottcassidy2000/math/blob/7034e98d0a2e06a6d991558d5c758ac31185cf21/research/cauchy-gilbreath-four-wheel-sites-row-nine-linear-sidecar.md) found a gap between the two four-site banks. **That gap is global, not a forward-prefix artifact.**

| Wheel sites | Clean raw | Clean XOR | One flagged loss, raw | One flagged loss, XOR |
|---|---:|---:|---:|---:|
| {3,5,7,8} | 4 | 3 | 8 | 4 |
| {8,10,11,12} | 1 | 1 | 2 | 2 |

A flagged loss is one erased sidecar report, not an erased wheel test or a missing baseline color. Raw reads may repeat; distinct reads attain both optimum costs too. The larger wheel bank has six distinct optimum erasure banks (270 multisets allowing repeats); the smaller has one distinct optimum (three multisets allowing repeats). For the smaller bank, read both nonparity bits at append 18. For the larger bank, the replay exports optimum sets and their exact discrepancy checks.

## Why later observations cannot erase the lower bound

Carry the exact integer diagonal through depth 83, a wheel phase until the last named site, the historical wall-failure flag and **every** row-nine discrepancy mask. In the append-84 startup there are 75 possible bad discrepancy masks for {3,5,7,8}. **Fifty** already have a bad representative whose entire retained diagonal equals the true integer diagonal at append 84. In the other bank, **two of the three** do. Append the original half-gap suffix to each such representative. Every remaining observed color, including row-nine addresses after append 84, is then exactly unchanged; the early marked wheel tests have already been checked. This proves that these particular bad witnesses remain feasible in the full finite panel.

For the hard bank, 25 of its 50 exact splices use only the seven effective columns at appends 15,16,18,20,23,25,28. On each splice the two nonparity digits at each of these positions disagree together, so arbitrary linear reports on the entire row reduce to linear functionals of these seven bits. Exact enumeration rejects every pair of functionals. For the raw lower bound even four of the compressed masks suffice: 3,4,16,32 have pairwise disjoint supports. With a flagged erasure, each support must be hit twice, giving eight raw reads. The other bank needs at least one report even with the whole panel, by any of its exact bad splices. A nonempty clean XOR bank of size k requires at least k+1 reports if any one may be erased (delete a report), and appending the XOR of the k reports attains that bound.

For the positive certificates the upper banks are checked against **all** locally allowed bad masks at append 84, not merely the globally extending subset. Reuse the [separate off-wall binary reset](https://github.com/eliottcassidy2000/math/blob/6959d4b14734d0e393ad19c00b6c1c56bcf8cc75/research/gilbreath-three-wheel-sites-ten-color-rows-and-one-bit.md) for the end of the finite wall; its eight-row version is also documented in the linked Cauchy comparison. The lower bounds concern row-nine residue reports under this fixed baseline, not queries touching other depths or higher integer digits, or a proof of the unrestricted conjecture.

## Standalone replay

```js
function panel(){
 const p=[], s=new Uint8Array(90000);
 for(let k=2;p.length<8194;k++)if(!s[k]){p.push(k);for(let i=k*k;i<s.length;i+=k)s[i]=1;}
 return p.slice(2).map((q,i)=>(q-p[i+1])/2);
}
const A=panel();const depth=83;
const di=(v,u)=>{let d=[u];for(let i=0;i<Math.min(v.length,depth);i++)d.push(Math.abs(d[i]-v[i]));return d;};
const T=[[]];for(const u of A)T.push(di(T.at(-1),u));
const code=d=>String.fromCharCode(...d);



function suffixMasks(sites,H){
 const W=[3,5,7,11,13], B=new Set(sites),last=sites.at(-1), T0=T;
 let live=[{d:[],p:3,bad:false,m:0n,word:""}];
 for(let n=1;n<=H;n++){
  const a=T0[n],Q=new Map();
  for(const s of live)for(let u=a[0]%8||8;u<=36;u+=8){
   const p=s.p+2*u;if(B.has(n)&&W.some(q=>p!==q&&p%q===0))continue;
   const d=di(s.d,u);if(d.some((v,j)=>j>0&&j<=8&&n!==j+1&&((v^a[j])&7)))continue;
   const bad=s.bad||(n<=84&&d.at(-1)>1),q=n<last?p:0;
   const m=s.m|(n>=11?BigInt(((d[9]^a[9])>>1)&3)<<BigInt(2*(n-11)):0n);
   const k=code(d)+"|"+q+"|"+Number(bad)+"|"+m;
   if(!Q.has(k))Q.set(k,{d,p:q,bad,m,word:s.word+String.fromCharCode(u)});
  }
  live=[...Q.values()];
 }
 const hot=new Set(), merges=new Map();
 for(const s of live)if(s.bad){
   hot.add(s.m);
   if(s.d.every((v,j)=>v===T0[H][j]))merges.set(s.m,s.word);
 }
 return {hot,merges};
}
const pop=m=>{let t=0;for(;m;m&=m-1n)t++;return t;};
function compress(S){
 const sites=[15,16,18,20,23,25,28];
 const common=sites.reduce((a,n)=>a|(3n<<BigInt(2*(n-11))),0n);
 return [...S].filter(m=>!(m&~common)).map(m=>{
   let u=0;for(let i=0;i<7;i++){
    const x=(m>>BigInt(2*(sites[i]-11)))&3n;
    if(x!==0n&&x!==3n)throw Error("unequal pair");
    if(x)u|=1<<i;
   }
   return u;
 });
}
function low(S){
 const masks=compress(S),pair=[];
 for(let x=0;x<128;x++)for(let y=x;y<128;y++)if(masks.every(z=>pop(BigInt(z&x))%2||pop(BigInt(z&y))%2))pair.push([x,y]);
 let best=8, examples=[];
 for(let x=0;x<128;x++)if(masks.every(z=>z&x)){
  const k=pop(BigInt(x));if(k<best){best=k;examples=[];}if(k===best)examples.push(x);
 }
 return {masks,pairs:pair.length,best,examples};
}


function pareto(S, distinct=false) {
 const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
 const masks=[];for(const m of [...new Set(S)].sort((a,b)=>pop(a)-pop(b)))if(!masks.some(q=>(q&m)===q))masks.push(m);
 let best=30,count=0,vis=new Set(),examples=[],min=Infinity;
 function rec(u,v,k){
  if(k>best)return;const key=u+":"+v;if(vis.has(key))return;vis.add(key);
  let need=0,menu=[],z=Infinity;
  for(const m of masks){
    const r=2-pop(u&m)-pop(v&m);if(r<=0)continue;
    const choices=[];for(let a=m&~(distinct?u:v);a;a&=a-1n)choices.push(a&-a);
    if(!choices.length||(distinct&&choices.length<r))return;
    const score=r===1?choices.length:choices.length*(choices.length+(distinct?-1:1))/2;
    if(score<z){need=r;z=score;menu=choices;if(z===1)break;}
  }
  if(need===0){if(k<best){best=k;count=0;examples=[];}count++;if(examples.length<20)examples.push([String(u),String(v)]);return;}
  if(k+need>best)return;
  for(let i=0;i<menu.length;i++){const a=menu[i];if(need===1){rec(u|a,v|(u&a),k+1);continue;}
   for(let j=i+(distinct?1:0);j<menu.length;j++){const b=menu[j];if((u|a)&b&&(distinct||(v|(u&a))&b))continue;rec(u|a|b,v|(u&a)|((u|a)&b),k+2);}
  }
 }
 rec(0n,0n,0);return {best,count,seen:vis.size,examples};
}

const cases=[[[3,5,7,8],75,50,3,4,8,270,6],[[8,10,11,12],3,2,1,1,2,3,1]];
const bit=n=>1n<<BigInt(2*(n-11));
const parity=m=>pop(m)%2;
const decode=m=>{let a=[];for(let i=0;i<148;i++)if(m>>BigInt(i)&1n)a.push([11+(i>>1),2<<(i&1)]);return a;};
for(const [B,L,G,x,raw,er,reps,distinct] of cases){
 const r=suffixMasks(B,84), lo=[...r.merges.keys()], hi=[...r.hot];
 const [a,b,c,d]=[pareto(lo),pareto(hi),pareto(lo,true),pareto(hi,true)];
 if(hi.length!==L||lo.length!==G||a.best!==er||b.best!==er||
    a.count!==reps||b.count!==reps||c.count!==distinct||d.count!==distinct||
    c.best!==er||d.best!==er)throw Error("erasure mismatch");
 if(B[0]===3){
   const g=low(lo);
   if(g.masks.length!==25||g.pairs||g.best!==raw||![3,4,16,32].every(m=>g.masks.includes(m)))throw Error("bad lower");
   const reports=[bit(16),bit(18)|bit(23),bit(25)];
   if(reports.length!==x||hi.some(m=>!reports.some(r=>parity(m&r))))throw Error("bad upper");
 }else if(lo.includes(0n)||hi.some(m=>!(m&bit(18))))throw Error("one-report mismatch");
 const opt=decode(BigInt(d.examples[0][0]));
 console.log({B,L,G,raw,cleanXor:x,erasureRaw:er,erasureXor:x+1,distinctOptimum:opt});
}
```
