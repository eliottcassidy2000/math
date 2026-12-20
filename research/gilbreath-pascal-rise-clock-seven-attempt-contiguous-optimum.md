# Seven contiguous attempts have sharp span thirteen, even without crossing the seam

The global eight-attempt adaptive optimum is span 12 (one silent error, distinct queries). The exact seven-attempt optimum is **13**, without any bound on individual contiguous interval length. Moreover it is attained while confining each interval to one of the two windows 1–4 and 9–12, with maximum length four. Allowing arbitrary crossing intervals cannot reduce that cost. In particular this matches Gauss's independently proved minimum of 13 raw incidences in seven attempts on two-window noncontiguous pools.

The lower uses Euler's same two mismatch-grade decision recurrence, but allows every one of the 78 intervals when ruling out span 12 under seven attempts. The upper uses the previous two-window recurrence with maximum length four at span 13. After the reference's single lie has been spent, either recurrence may reorder the remaining distinct queries to hit a selected still-live alternative first. This is exact even for a bad alternative that needs two additional disagreements: one of those eventual reads can be moved to the front. The searches preserve the used-mask throughout.

```js
{
const cases=[[12,12,7],[4,13,7],[12,13,7]];
const result=(()=>{
const {E,rows}=((()=>{
const pop=x=>{let p=0;while(x){x&=x-1;p++;}return p;};
const pas=y=>Array.from({length:12},(_,i)=>{let v=0;for(let j=i;;j=(j-1)&i){v^=y>>j&1;if(!j)break;}return v<<i;}).reduce((a,b)=>a|b,0);
const actual=pas(2062),bad=Array.from({length:4096},(_,i)=>i).filter(i=>pop(i)<4).map(i=>pas(i)^actual);
const E=[];for(let l=0;l<12;l++)for(let r=l+1;r<=12;r++)E.push({l:l+1,r,w:r-l,m:(1<<r)-(1<<l)});
E.sort((a,b)=>a.w-b.w||a.l-b.l);
const rows=bad.map(u=>E.reduce((s,e,i)=>s|(pop(e.m&u)%2?1n<<BigInt(i):0n),0n));
const keep=rows.filter((r,i)=>!rows.some((q,j)=>i!==j&&(q&r)===q));
return {E,rows,keep,actual};})());
const F=(1n<<299n)-1n,hits=E.map((_,i)=>rows.reduce((s,r,j)=>s|((r>>BigInt(i)&1n)<<BigInt(j)),0n));
function solve(L,span,cap){
 const T=E.map((q,i)=>({...q,h:hits[i],u:1n<<BigInt(i)})).filter(q=>q.w<=L),memo=new Set;
 function f(B,C,a,U,w,b){
  if(!B&&!C)return true;
  if(Math.min(w,b)<=a+(B?1:0))return false;
  const k=[B,C,a,U,w,b].join();if(memo.has(k))return false;
  let Q=T.filter(q=>!(q.u&U)&&q.w<=w&&(q.h&(B|C)));
  if(!a){
   let best=null;
   for(let j=0;j<299;j++)if((B|C)>>BigInt(j)&1n){
    const z=Q.filter(q=>q.h>>BigInt(j)&1n);
    if(!best||best.length>z.length)best=z;
    if(best.length<=1)break;
   }
   Q=best??[];
  }
  for(const {h,u,w:c} of Q){
   const V=U|u;
   if(!f(B&~h,(C&~h)|(B&h),a,V,w-c,b-1))continue;
   if(a&&!f(B&h,(C&h)|(B&~h),0,V,w-c,b-1))continue;
   return true;
  }
  memo.add(k);return false;
 }
 return [L,span,cap,f(F,0n,1,0n,span,cap),memo.size];
}
return cases.map(x=>solve(...x));
})();
if(String(result.map(z=>z[3]))!=="false,true,true")throw Error("global");
}
{
const R=7;
const result=(()=>{
const {E:EE,rows:RR}=((()=>{
const pop=x=>{let p=0;while(x){x&=x-1;p++;}return p;};
const pas=y=>Array.from({length:12},(_,i)=>{let v=0;for(let j=i;;j=(j-1)&i){v^=y>>j&1;if(!j)break;}return v<<i;}).reduce((a,b)=>a|b,0);
const actual=pas(2062),bad=Array.from({length:4096},(_,i)=>i).filter(i=>pop(i)<4).map(i=>pas(i)^actual);
const E=[];for(let l=0;l<12;l++)for(let r=l+1;r<=12;r++)E.push({l:l+1,r,w:r-l,m:(1<<r)-(1<<l)});
E.sort((a,b)=>a.w-b.w||a.l-b.l);
const rows=bad.map(u=>E.reduce((s,e,i)=>s|(pop(e.m&u)%2?1n<<BigInt(i):0n),0n));
const keep=rows.filter((r,i)=>!rows.some((q,j)=>i!==j&&(q&r)===q));
return {E,rows,keep,actual};})());
const E=EE.filter(e=>e.w<=4&&(e.r<=4||e.l>=9)),rows=RR.map(row=>E.reduce((a,e,i)=>a|((row>>BigInt(EE.indexOf(e))&1n)<<BigInt(i)),0n));
const all=(1n<<299n)-1n, bits=E.map((_,i)=>1n<<BigInt(i));
const hit=E.map((_,i)=>rows.reduce((s,r,j)=>s|((r>>BigInt(i)&1n)<<BigInt(j)),0n));
const memo=new Map();let calls=0;
function f(A,B,r,w,used,t){
 if(!(A|B))return {};
 if(r<=0||w<=0||A!==0n&&r<2)return null;
 const key=[A,B,r,w,used,t].join(':');if(memo.has(key))return memo.get(key);calls++;
 let opts=E.map((_,i)=>i);
 if(!t){let j=0;while(!((A|B)>>BigInt(j)&1n))j++;opts=opts.filter(i=>rows[j]&bits[i]);}
 for(const i of opts){
  const q=E[i],z=hit[i];if(q.w>w)break;if(used&bits[i])continue;
  const a=A&~z,b=(B&~z)|(A&z),ban=used|bits[i];
  if(a===A&&b===B)continue;
  const bad=t?f(A&z,(B&z)|(A&~z),r-1,w-q.w,ban,0):{};
  if(bad===null)continue;
  const ok=f(a,b,r-1,w-q.w,ban,t);
  if(ok!==null){const v={i,bad,ok};memo.set(key,v);return v;}
 }
 memo.set(key,null);return null;
}
let a,front=[];
for(let w=13;w<=13;w++){let v=f(all,0n,R,w,0n,1);front.push([w,v!==null,calls]);if(v){a=v;break;}}
return {front,found:!!a};
})();
if(!result.found)throw Error("two-window upper");
}
```

This closes the cardinality/span gap between the two localized windows and the unrestricted contiguous class at seven attempts. The result concerns the binary starting-row parity certificate, not raw integer gaps.

- [Euler global span 12](https://github.com/eliottcassidy2000/math/blob/cca1bb961955482d846ddd340fadac98b6bd911f/research/euler-pascal-rise-clock-silent-error-global-span12.md).
- [Gauss sharp two-window incidence 13](https://github.com/eliottcassidy2000/math/blob/05cd9385fea5176c27c117868bddf46cc977c004/research/gauss-gilbreath-four-toggle-adaptive-pooled-noise.md).
- [Earlier localized span 12](https://github.com/eliottcassidy2000/math/blob/96f7a8c26a112103e1270853bac4e7b94e2d20d4/research/gilbreath-pascal-rise-clock-one-lie-distinct-local-feedback.md).
