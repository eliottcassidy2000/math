'use strict';

const result=(()=>{
const p=[];
for(let n=191904001;n<=191919001;n+=2){
 let d=3;while(d*d<=n&&n%d)d+=2;if(d*d>n)p.push(n);
}
const A=p.indexOf(191913031),L=-80,H=180,D=72;
if(p[A-1]!==191912783)throw Error("anchor");
const a=p.map((x,i)=>i?x-p[i-1]:0);
for(let t=2;t<=172;t++)for(let j=a.length-1;j>=t;j--)a[j]=Math.abs(a[j]-a[j-1]);
const x=a.slice(A+L,A+H+1);
if(x.filter(h=>h>4).length!==31)throw Error("hot slots");

function solve(x,L,H,D,enableUp,enableDown,fixed=[],wide=[]){
 const max=Math.max(...x),N=x.length,E=Array(max+1),V=Array(max+1).fill(N), M=Array.from({length:max+1},(_,i)=>i), T=new Map, F=new Map, B=new Map;
 const choices=x.map((h,i)=>fixed.includes(i+L)?[h]:h===0||h===4?[h,4-h,...(enableUp.includes(i+L)?[8]:[])]:h>4&&enableDown?(wide.includes(i+L)?Array.from({length:1+Math.floor(h/4)},(_,j)=>h-4*j):[h,h-4]):[h]);
 function mk(i,A){if(A.every(v=>v===A[0]))return A[0];const k=i+":"+A.join();if(T.has(k))return T.get(k);if(T.size>400000)throw Error("node cap at "+i);const j=E.length;E.push(A);V.push(i);M.push(Math.max(...A.map(a=>M[a])));T.set(k,j);return j;}
 function op(a,b,mode){if(a===b)return mode?a:0;if(a>b)[a,b]=[b,a];if(b<=max)return mode?a|b:Math.abs(a-b);const C=mode?B:F,k=a+":"+b;if(C.has(k))return C.get(k);
  const i=Math.min(V[a],V[b]);const q=mk(i,choices[i].map((_,j)=>op(V[a]===i?E[a][j]:a,V[b]===i?E[b][j]:b,mode)));C.set(k,q);return q;}
 const P=new Map;function hot(a){if(a<=max)return +(a>4);if(P.has(a))return P.get(a);const z=mk(V[a],E[a].map(hot));P.set(a,z);return z;}
 let row=choices.map((A,i)=>mk(i,A)),fail=0;const g=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0, last=Array(N).fill(0),bad=[];
 for(let d=0;d<=D;d++){
  for(let j=L+d;j<=H;j++){const i=j-L,a=row[i];if(M[a]>4){last[i]=d+1;if(d>=g(j)&&d<=Math.max(g(j),g(j-1))){bad.push([j,d,M[a]]);fail=op(fail,hot(a),1);}}}
  if(d<D)for(let i=N-1;i>d;i--)row[i]=op(row[i],row[i-1],0);
 }
 if(last.includes(D+1))throw Error("depth insufficient "+D);
 const C=new Map;
 function ms(a){if(a<=max)return a?[0n]:[];if(C.has(a))return C.get(a);const i=V[a],z=1n<<BigInt(i);let A=[];
 for(let j=0;j<E[a].length;j++)for(let w of ms(E[a][j])){if(j)w|=z;if(A.some(y=>(w&y)===y))continue;A=A.filter(y=>(w&y)!==w);A.push(w);}C.set(a,A);return A;}
 const pos=m=>choices.flatMap((_,i)=>m>>BigInt(i)&1n?[i+L]:[]);
 const supports=[]; const runs=[];for(let i=0;i<N;i++)if(last[i]){const j=i+L,v=last[i],r=runs.at(-1);if(r&&r[1]===j-1){r[1]=j;r[2]=Math.max(r[2],v);}else runs.push([j,j,v]);}
 const c=[0];for(let j=1;j<=runs.length;j++){let m=0,best=Infinity;for(let i=j-1;i>=0;i--){m=Math.max(m,runs[i][2]);best=Math.min(best,c[i]+runs[j-1][1]-runs[i][0]+1+m);}c.push(best);}
 const sites=[16,17,40,41,42,98], dim=sites.map(j=>choices[j-L].length);
 const count=dim.reduce((a,b)=>a*b,1);
 const words=Array.from({length:count},(_,t)=>dim.map(d=>{const z=t%d;t=(t-z)/d;return z;}));
 const memo=new Map();
 function exists(a,w){if(a<=max)return Boolean(a);if(memo.has(a))return memo.get(a);
 const i=sites.indexOf(V[a]+L), ans=i<0?E[a].some(z=>exists(z,w)):exists(E[a][w[i]],w);
 memo.set(a,ans);return ans;}
 const failWords=words.filter(w=>{memo.clear();return exists(fail,w);});
 return {words,failWords};

}
const up=[4,5,20,21,22,23,28,30,31,37,44,46,48,50,51,52,53,54,58,60,61],wide=[40,41,42];

const {words,failWords}=solve(x,L,H,D,up,true,[],wide);
const adverse=v=>!!(v[5]||v[0]&&v[1]||v[2]>=5&&v[3]===5&&v[4]===6);
const bad=new Set(failWords.map(v=>v.join(',')));
for(const w of words)if(bad.has(w.join(','))!==adverse(w))throw Error("projected failure mismatch");
function panels(w){
 let r=x.slice();[16,17,40,41,42,98].forEach((i,j)=>r[i-L]-=4*w[j]);
 const g=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
 for(let t=0;t<=63;t++){
  for(let j=L+t;j<=H;j++)if(t>=g(j)&&t<=Math.max(g(j),g(j-1))&&r[j-L-t]>4)return true;
  r=r.slice(1).map((v,i)=>Math.abs(v-r[i]));
 }return false;
}
const W=[[0,0,5,5,6,0],...[0,1,2,3,4].map(z=>[0,0,z===2?5:0,z===2?5:0,z,1])];
if(W.some(w=>!panels(w)))throw Error("concrete witness");
const obs=w=>[(w[0]+w[5])%5,w[4]%5];
if(failWords.some(w=>obs(w).every(v=>!v)))throw Error("quinary zero fiber");
for(let v=0;v<25;v++) {
 const a=v%5,b=v/5|0, dot=w=>w.reduce((s,x,j)=>s+x*[0,0,0,0,a,b][j],0)%5;
 if(W.filter(w=>dot(w)).length>5)throw Error("witness bound");
}
for(let m=0;m<16;m++){
 if(W.every(w=>w.slice(2).reduce((s,v,j)=>s+v*(m>>j&1),0)%2))throw Error("binary mix");
}
return {words:words.length,fails:failWords.length,quinaryZero:words.filter(w=>obs(w).every(v=>!v)).length,witnesses:W};
})();

console.log(JSON.stringify(result));
