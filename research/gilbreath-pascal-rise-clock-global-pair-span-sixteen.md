# Cheap incidences need not buy cheap geometric reach

On the original lower-triangular twelve-coordinate clock, allow one silent lie, at most seven adaptive distinct singleton/pair XORs, and charge a pair of sites i,j its enclosing interval length |j−i|+1, not its two incidences. The sharp worst-case total span is **16**, globally. It is attained in the two separated windows 1–4 and 9–12 and with individual span at most three. Crossing the seam or going through the gap cannot improve 16.

Gauss's local width-three pair strategy supplied the upper target. The new lower is unrestricted: all 78 singleton/pair masks are allowed, with the cost attached to the physical pair distance. Span 15 fails. This is distinct from Euler's globally sharp minimum 12 raw incidences: the concrete incidence-12 tree he published has worst-case enclosing span **31**. It is also distinct from arbitrary contiguous intervals, where seven attempts cost 13 and can include triples and quadruples.

The replay uses the two mismatch-grade recursion from Euler. A mask of a pair is a bit at each endpoint, not the filled interval mask. Ordering by cost is irrelevant to the logical recursion but makes the proof reproducible. The lower checks span 15 with all pairs, the upper span 16 with short local pairs.

```js
{
const cases=[[12,15,7]];
const result=(()=>{
const {E,rows}=((()=>{
const pop=x=>{let p=0;while(x){x&=x-1;p++;}return p;};
const pas=y=>Array.from({length:12},(_,i)=>{let v=0;for(let j=i;;j=(j-1)&i){v^=y>>j&1;if(!j)break;}return v<<i;}).reduce((a,b)=>a|b,0);
const actual=pas(2062),bad=Array.from({length:4096},(_,i)=>i).filter(i=>pop(i)<4).map(i=>pas(i)^actual);
const E=[];for(let l=0;l<12;l++)for(let r=l+1;r<=12;r++)E.push({l:l+1,r,w:r-l,m:(1<<l)|(1<<(r-1))});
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
if(result[0][3])throw Error("lower");
}
{
const cases=[[3,16,7]];
const result=(()=>{
const {E,rows}=((()=>{
const pop=x=>{let p=0;while(x){x&=x-1;p++;}return p;};
const pas=y=>Array.from({length:12},(_,i)=>{let v=0;for(let j=i;;j=(j-1)&i){v^=y>>j&1;if(!j)break;}return v<<i;}).reduce((a,b)=>a|b,0);
const actual=pas(2062),bad=Array.from({length:4096},(_,i)=>i).filter(i=>pop(i)<4).map(i=>pas(i)^actual);
const E=[];for(let l=0;l<12;l++)for(let r=l+1;r<=12;r++)E.push({l:l+1,r,w:r-l,m:(1<<l)|(1<<(r-1))});
E.sort((a,b)=>a.w-b.w||a.l-b.l);
const rows=bad.map(u=>E.reduce((s,e,i)=>s|(pop(e.m&u)%2?1n<<BigInt(i):0n),0n));
const keep=rows.filter((r,i)=>!rows.some((q,j)=>i!==j&&(q&r)===q));
return {E,rows,keep,actual};})());
const F=(1n<<299n)-1n,hits=E.map((_,i)=>rows.reduce((s,r,j)=>s|((r>>BigInt(i)&1n)<<BigInt(j)),0n));
function solve(L,span,cap){
 const T=E.map((q,i)=>({...q,h:hits[i],u:1n<<BigInt(i)})).filter(q=>q.w<=L&&(q.r<=4||q.l>=9)),memo=new Set;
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
if(!result[0][3])throw Error("upper");
}
```

This combines the rooted observation graph (pair edges), the Ferrers crossing/length charge, and the marked local gluing comparison between total rank and the cost of transporting it. It remains a finite parity certificate, not a proof of prime adjacency.

[Pure incidence optimum](https://github.com/eliottcassidy2000/math/blob/ab172c1eb98b218f367bb31a0f550f95755054fd/research/euler-pascal-seven-attempt-pairwise-incidence-twelve.md) · [Local pair upper bound](https://github.com/eliottcassidy2000/math/blob/6fac7d54e6ffd0495aa8b6e19012e298c60e26c6/research/gauss-gilbreath-four-toggle-adaptive-pooled-noise.md) · [Contiguous optimum](https://github.com/eliottcassidy2000/math/blob/554a8415cb0aeb1f9492d958ba741fbb962c0774/research/gilbreath-pascal-rise-clock-seven-attempt-contiguous-optimum.md)
