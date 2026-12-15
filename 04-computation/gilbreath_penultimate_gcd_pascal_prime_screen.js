'use strict';
function sieve(N){const q=new Uint8Array(N+1);const p=[];for(let i=2;i<=N;i++)if(!q[i]){p.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)q[j]=1;}return p;}
function gcd(a,b){while(b){[a,b]=[b,a%b];}return a;}
function fold(a){return a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
function bound(a){let cap=0,g=0;for(const x of a){cap=Math.max(cap,x);g=gcd(g,x);}if(!g)return [0,0];let bit=0,n=a.length-1;for(let t=n;;t=(t-1)&n){bit^=(a[t]/g)&1;if(!t)break;}let u=cap/g;return [g*bit,g*(u-((u^bit)&1))];}
function compare(A,B){return B[1]===0||A[1]<B[0] ? -1 : A[0]>=B[1]&&B[0]>0 ? 1 : 0;}
function run(limit=300000){
const p=sieve(limit).slice(1), gaps=p.slice(1).map((x,i)=>(x-p[i])/2);const d=fold(gaps), rows=[null,d];for(let j=2;j<=32;j++)rows[j]=fold(rows[j-1]);
const totals={}, examples={};for(const j of [2,3,4,5,6,8,12,16,32]){let z=totals[j]={n:0,ex:0,yes:0,actualNo:0,strictLoss:0,unknownNo:0};for(let i=0;i+j<=d.length;i++){const A=bound(d.slice(i,i+j-1)),B=bound(d.slice(i+1,i+j));const L=rows[j-1][i],R=rows[j-1][i+1],real=R>0&&L>=R;const call=compare(A,B);z.n++;if(!real)z.actualNo++;if(call<0){if(real)throw Error("false exclusion");z.ex++;if(A[1]<B[0])z.strictLoss++;}else if(call>0){if(!real)throw Error("false acceptance");z.yes++;}else if(!real)z.unknownNo++;
if(j===8 && A[1]<B[0] && !examples.eight)examples.eight={p:p.slice(i,i+j+2),gaps:gaps.slice(i,i+j+1),A,B,L,R};}}
const signatures=new Map();let alias;for(let i=0;i+3<=gaps.length;i++){const a=gaps.slice(i,i+3);const [x,y]=fold(a);if(a[0]===a[1]||a[1]===a[2]||x===y||!y)continue;const key=[...a.map(x=>x%4),Math.sign(a[1]-a[0]),Math.sign(a[2]-a[1])].join(",");const hit={p:p.slice(i,i+4),a,x,y,yes:x>=y};const prev=signatures.get(key);if(prev&&prev.yes!==hit.yes&&!alias)alias=[prev,hit];if(!prev)signatures.set(key,hit);}
return {limit,p:p.length,totals,examples,alias};}
console.log(JSON.stringify(run(),null,2));
