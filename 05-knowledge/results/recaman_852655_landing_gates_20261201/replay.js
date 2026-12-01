"use strict";
class Ranges {
 constructor(){this.a=[];}
 predecessor(x){let l=0,r=this.a.length;while(l<r){let j=(l+r)>>1;if(this.a[j][0]<=x)l=j+1;else r=j;}return l-1;}
 has(x){let i=this.predecessor(x);return i>=0&&this.a[i][1]>=x;}
 insert(L,R){let a=this.a, i=this.predecessor(L);if(i<0||a[i][1]+1n<L)i++;
 let j=i;while(j<a.length&&a[j][0]<=R+1n){if(a[j][0]<L)L=a[j][0];if(a[j][1]>R)R=a[j][1];j++;}
 if(j===i+1&&a[i][0]===L&&a[i][1]===R)return;
 a.splice(i,j-i,[L,R]);}
 minusHazard(b){let steps=0n;
 while(b>=0n){let k=this.predecessor(b);if(k<0||this.a[k][1]<b)return steps;
 let jump=(b-this.a[k][0])/3n+1n;b-=3n*jump; steps+=jump;}
 return null; // never becomes nonnegative again
 }
}
function skip(n,x,S,limit, trace=null,maxOps=Infinity){
 let i=0,max=0n, bulk=0;for(;n<limit&&i<maxOps;i++){
  let k=(limit-n)/2n,j=S.predecessor(x-1n);if(x<k)k=x;
  if(j>=0){let hi=S.a[j][1];let z=x-1n-(hi>=x?x-1n:hi);if(z<k)k=z;}
  let m=S.minusHazard(x-n-1n);if(m!==null&&m<k)k=m;
  if(k>0n){
   if(trace)trace({n,x,k});
   S.insert(x-k,x-1n);
   S.insert(x+n+1n,x+n+k);
   n+=2n*k;x-=k;if(k>max)max=k;bulk++;
  }else{let q=x-(++n);x=q>=0n&&!S.has(q)?q:x+n;S.insert(x,x);}
 }
 return {n,x,i,bulk,max};
}
function accelerate(limit){const S=new Ranges();S.insert(0n,0n);return {summary:skip(0n,0n,S,limit),S};}
function h(R) {
 const n=R.length, M=1<<n, d=new Uint32Array(M*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++)if(d[m*n+i])
 for(let s=R[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m|b)*n+j]+=d[m*n+i];}
 return d.slice((M-1)*n).reduce((a,b)=>a+b,0);
}

function check(x){if(!x)throw Error("assertion failed");}
function direct(k,wanted){
 let x=0,S=new Set([0]),first=new Map(),terms=new Map();
 for(let i=1;i<=k;i++){
  let a=x-i;x=a>=0&&!S.has(a)?a:x+i;
  if(!S.has(x)&&wanted.has(x))first.set(x,i);
  if(i>=4817&&i<=4827||i>=246750&&i<=246756)terms.set(i,x);
  S.add(x);
 }
 return {x,S,first,terms};
}
const d=direct(2_000_000,new Set([370,371,373,5501,852655,852656]));
const g=accelerate(2_000_000n);
const count=g.S.a.reduce((a,[l,r])=>a+r-l+1n,0n);
check(g.summary.x===BigInt(d.x)&&count===BigInt(d.S.size));
for(const v of d.S)check(g.S.has(BigInt(v)));
for(const [v,i] of [[370,108],[371,4825],[373,4821],[5501,2746],[852656,246755]])check(d.first.get(v)===i);
for(const [i,v] of [[4821,373],[4823,372],[4825,371],[4826,5197],[4827,10024],[246751,359146],[246754,605901],[246755,852656],[246756,605900]])check(d.terms.get(i)===v);
check(!d.S.has(852655));
let R=new Ranges();R.insert(0n,0n);
const high=skip(0n,0n,R,10n**30n,null,50000);
check(high.n===98664752n&&high.x===203132892n&&R.a.length===13460);
check(!R.has(852654n)&&!R.has(852655n)&&R.has(852656n));
let x=0,S=new Set([0]);
for(let n=1;n<=1306;n++){
 const minus=n===408;if(minus)check(x>=n&&!S.has(x-n));
 x+=minus?-n:n;S.add(x);
}
check(x===852655&&1305*1306/2<852655);
const B=[
 [5,[2,4,9,3]],
 [31,[42,4,9,18,39,14]],
 [5501,[120,189,521,256,492,204,142,13,743,251]]
];
let prod=1;
for(const [N,A] of B){check(h(A)===N);prod*=N;}
check(prod===852655);
console.log(JSON.stringify({high,rangeCount:R.a.length, first:[...d.first], literalFinal:d.x,literalSeen:d.S.size,tournamentFactors:B},(_,v)=>typeof v==="bigint"?String(v):v));
