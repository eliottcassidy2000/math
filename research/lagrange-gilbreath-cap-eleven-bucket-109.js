#!/usr/bin/env node
"use strict";
// Independent 109-bucketed interval join, based on Euler's tape.
// Run with: node lagrange-gilbreath-cap-eleven-bucket-109.js
function replay(z,K,rev) {
 const M=614889782588491410n, start=rev?91554683050211033n:523335099538278551n, span=z.at(-1);
 const off=rev?z.map(x=>span-x).reverse():z;
 const isprime=p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>=2;};
 const mod=(a,p)=>(a%p+p)%p;
 const binv=(a,p)=>{const src=a;let b=p,x=1n,y=0n;while(a){const q=b/a;[a,b]=[b%a,a];[x,y]=[y-q*x,x];}if(mod(src*y,p)!==1n)throw Error("inverse");return mod(y,p);};
 const prime=Array.from({length:701},(_,p)=>p).filter(isprime), gates=[];
 for(const p of prime) {
  const P=BigInt(p);
  if(p<=47){if(off.some(d=>(Number(start%P)+d)%p===0)||M%P)throw Error("base wheel");continue;}
  const banned=new Uint8Array(p);for(const d of off)banned[(p-d%p)%p]=1;
  const alpha=Number(M%P),b=Number(start%P),allow=[];
  for(let k=0;k<p;k++)if(!banned[(b+alpha*k)%p])allow.push(k);
  gates.push([p,allow,banned]);
 }
 function crt(g) {
  let P=1n, a=[0n];
  for(const [p,rs] of g){const q=BigInt(p),u=binv(P%q,q),next=[];for(const x of a)for(const r of rs)next.push(x+P*mod((BigInt(r)-x)*u,q));a=next;P*=q;}
  return [P,a];
 }
 const [A,L]=crt(gates.slice(0,8)),[Bn,R]=crt(gates.slice(8,13)),U=binv(A%Bn,Bn),B=Number(Bn),[p109,allowed109]=gates[13];
 if(p109!==109||!Number.isSafeInteger(B))throw Error("split");
 const buckets=Array.from({length:p109},()=>[]);
 for(const b of R){const x=Number(b*U%Bn);buckets[x%p109].push(x);}
 for(const b of buckets)b.sort((a,b)=>a-b);
 const p109n=BigInt(p109), inverse109=Number(binv(A%p109n,p109n));
 const goodD=Array.from({length:p109},(_,a)=>allowed109.map(k=>mod((k-a)*inverse109,p109)));
 const b109=B%p109, last=gates.slice(14).filter(([p])=>p<=139).map(([p,s])=>{const ok=new Uint8Array(p);for(const x of s)ok[x]=1;return [p,BigInt(p),Number(A%BigInt(p)),ok];});
 const factors=gates.filter(([p])=>p>139).map(([p,,bad])=>[p,BigInt(p),bad]);
 const hist={},failed=[];let count=0,join109=0,maxprime=0,priorcount=0,prior109=0;
 function lb(a,x){let l=0,r=a.length;while(l<r){const m=(l+r)>>>1;if(a[m]<x)l=m+1;else r=m;}return l;}
 const Kprior=10n**21n;
 for(const a of L){
  if(a>K)continue;
  const lim=(K-a)/A,oldlim=a<=Kprior?(Kprior-a)/A:-1n;
  if(lim>=Bn||!Number.isSafeInteger(Number(lim)))throw Error("one-period bound");
  const v=Number(a*U%Bn), end=v+Number(lim), prior=Number(oldlim), vd=v%p109;
  const rd=goodD[Number(a%p109n)];
  const aMod=last.map(([p,P])=>Number(a%P));
  function go(lo,hi,wr) {
   for(const r of rd) {
    const bucket=buckets[mod(vd-wr*b109+r,p109)],i0=lb(bucket,lo),i1=lb(bucket,hi+1);
    join109+=i1-i0;
    for(let i=i0;i<i1;i++) {
     const d=bucket[i]-v+wr*B,isold=d<=prior;if(isold)prior109++;
     let j=0;
     for(;j<last.length;j++){const [p,,c,ok]=last[j];if(!ok[(aMod[j]+c*(d%p))%p])break;}
     if(j!==last.length)continue;
     count++;if(isold)priorcount++;
     const n=start+M*(a+A*BigInt(d));let found=false;
     for(const [p,P,bad] of factors){const r=Number(n%P);if(bad[r]){if(n<=P)throw Error("small prime exception");hist[p]=(hist[p]??0)+1;maxprime=Math.max(maxprime,p);found=true;break;}}
     if(!found)failed.push(String(n));
    }
   }
  }
  if(end<B)go(v,end,0);else{go(v,B-1,0);go(0,end-B,1);}
 }
 return {reverse:rev, join109,count,prior109,priorcount,maxprime,hist,failed};
}
function smallStartReplay(){
 const p=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
 let checked=0,best=0;
 for(let n=3;n<=139;n+=2)if(p(n)){
  const a=[];let q=n;for(let i=0;i<140;i++){let r=q+2;while(!p(r))r+=2;if(r-q>22)break;a.push((r-q)/2);q=r;}
  const D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));let old=-1,score=0;
  for(let j=2;j<a.length;j++){const x=D(a[j-2],a[j-1],a[j]);if(x%3===0&&old>=0&&old!==x)score++;else score=0;best=Math.max(best,score);old=x%3?-1:x;}
  checked++;
 }
 if(best>=137)throw Error("small-prime exception");
 return {checked,best};
}
const z=[0,20,42,56,62,66,68,90,98,108,116,138,140,150,168,188,206,210,228,248,270,278,300,320,338,348,350,366,380,396,398,408,410,432,440,462,476,482,486,492,506,528,536,558,578,600,608,630,650,668,678,696,716,738,746,768,788,810,812,822,830,852,860,870,878,900,902,912,920,942,956,962,966,968,990,992,996,1008,1028,1050,1052,1068,1070,1092,1106,1122,1136,1158,1160,1182,1190,1200,1208,1230,1232,1242,1250,1272,1286,1308,1316,1326,1328,1350,1370,1388,1392,1410,1430,1442,1446,1448,1470,1472,1476,1482,1496,1518,1526,1536,1538,1560,1580,1602,1616,1622,1626,1628,1650,1652,1662,1680,1700,1718,1722,1740,1760,1778,1788,1806,1826];
const K=10n**22n;
const small=smallStartReplay();
if(small.checked!==33||small.best!==3)throw Error("small-start audit");
const expected=[{"reverse":false,"join109":262524441,"count":257944,"prior109":26255970,"priorcount":25759,"maxprime":229,"hist":{"149":174931,"151":53704,"157":20444,"163":5753,"167":1814,"173":772,"179":319,"181":131,"191":41,"193":21,"197":6,"199":6,"211":1,"229":1},"failed":[]},{"reverse":true,"join109":262537903,"count":257758,"prior109":26246158,"priorcount":25918,"maxprime":229,"hist":{"149":174455,"151":54267,"157":20293,"163":5731,"167":1801,"173":710,"179":306,"181":118,"191":49,"193":13,"197":10,"199":2,"211":2,"229":1},"failed":[]}];
for(const rev of [false,true]){
 const result=replay(z,K,rev);
 if(JSON.stringify(result)!==JSON.stringify(expected[Number(rev)]))
   throw Error(JSON.stringify(result));
 console.log(JSON.stringify(result,null,2));
}
