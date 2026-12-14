function cert(W,cap,d,H){
const gcd=(a,b)=>b?gcd(b,a%b):a;
const apex=(a)=>{for(;a.length>1;a=a.slice(1).map((x,i)=>Math.abs(x-a[i])));return a[0]};
const key=(p,a)=>p+":"+a.join("");const N=[],I=new Map;
function rec(s,p,a){if(a.length===d+1){let v=apex(a);if(v===0||v===H)I.set(key(s,a),N.push([s,a,p,v])-1);return}for(let g=1;g<=cap;g++)if(gcd((p+2*g)%W,W)===1)rec(s,(p+2*g)%W,[...a,g]);}
for(let p=0;p<W;p++)if(gcd(p,W)===1)rec(p,p,[]);
const A=N.map(([s,a,p])=>Array.from({length:cap},(_,i)=>i+1).map(g=>I.get(key((s+2*a[0])%W,[...a.slice(1),g]))).filter(x=>x!==undefined));const R=A.map(()=>[]);A.forEach((a,i)=>a.forEach(j=>R[j].push(i)));
const live=N.flatMap((x,i)=>x[3]===H?[i]:[]),rel=new Set(live);for(const ed of [A,R]){let q=live.slice(),s=new Set(q);for(let j=0;j<q.length;j++)for(const k of ed[q[j]])if(!s.has(k)){s.add(k);q.push(k)}for(const i of s)rel.add(i);}
const deg=A.map(()=>0),len=A.map(()=>1);for(const i of rel)for(const j of A[i])if(rel.has(j))deg[j]++;
let q=[...rel].filter(i=>deg[i]===0);for(let i=0;i<q.length;i++)for(const j of A[q[i]])if(rel.has(j)){len[j]=Math.max(len[j],len[q[i]]+1);if(--deg[j]===0)q.push(j)}
if(q.length!==rel.size)return{W,cap,d,H,cyc:rel.size-q.length,count:N.length};
const L=len.reduce((a,b)=>Math.max(a,b),0);let ans=0,wit;
for(let l=L;l>=1&&!ans;l--){let cur=A.map((_,i)=> rel.has(i)?(N[i][3]===H?2:1):0);const paths=[];paths[l-1]=cur;
 for(let j=l-2;j>=0;j--){let next=A.map(()=>0);const take=(j&(l-1))===j;for(const i of rel)for(const z of A[i])if(rel.has(z)){let v=cur[z];if(take&&N[i][3]===H)v=((v&1)<<1)|((v&2)>>1);next[i]|=v;}cur=next;paths[j]=cur;}
 let i=cur.findIndex(x=>x&2);
 if(i>=0){ans=l;let need=1,w=[...N[i][1]],start=N[i][0];for(let j=0;j<l-1;j++){if((j&(l-1))===j&&N[i][3]===H)need^=1;i=A[i].find(z=>paths[j+1][z]&(1<<need));w.push(N[i][1].at(-1));}wit={start,w,apex:apex(w)};if(wit.apex!==H)throw wit;}
}
return {W,cap,d,H,N:N.length,rel:rel.size,L,ans,depth:ans+d-1,wit};
}
const assert=require("node:assert/strict");
const cases=[[165,5,2,3,63],[231,5,2,3,79],[1155,5,2,3,40],[1155,6,3,4,32],[15015,6,3,4,28]];
for(const [W,c,d,h,want] of cases){const r=cert(W,c,d,h);assert.equal(r.depth,want);console.log(JSON.stringify(r));}
const small=cert(105,5,2,3);assert(small.cyc>0);
const word=[5,1,5,4,5,1,5,4,5,4,5,4,3,2,3,4,5,4,5,4,3,2,3,4,5,4,5,1];
let p=1;for(const g of word){p=(p+2*g)%105;assert(p%3&&p%5&&p%7);}assert.equal(p,1);
const binary=word.map((x,i)=>+(Math.abs(x-word[(i+1)%word.length])===4));
let period=1;while(binary.length%period||!binary.every((x,i)=>x===binary[i%period]))period++;assert.equal(period,28);
const N=2000000,s=new Uint8Array(N+1);for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
const ps=[];for(let i=3;i<=N;i+=2)if(!s[i])ps.push(i);
for(const cap of [4,5,6]){let start=0,stats={},longest=0;
 for(let j=0;j<ps.length;j++)if(j===ps.length-1||ps[j+1]-ps[j]>2*cap){
  if(j>start){let x=Array.from({length:j-start},(_,k)=>(ps[start+k+1]-ps[start+k])/2);
   longest=Math.max(longest,x.length);
   for(let d=0;x.length;d++,x=x.slice(1).map((y,i)=>Math.abs(x[i]-y)))
     for(let a=0;a<x.length;a++)if(x[a]>=2&&(stats[x[a]]?.[0]??-1)<d)stats[x[a]]=[d,ps[start+a],ps[start+a+d+1]];
  }start=j+1;
 }
 assert.equal(longest,{4:28,5:28,6:37}[cap]);console.log({cap,longest,stats});
}
