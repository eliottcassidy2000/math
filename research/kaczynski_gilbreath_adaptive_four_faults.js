"use strict";
// Run: node kaczynski_gilbreath_adaptive_four_faults.js
const O=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292], D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i])), gaps=a=>D(a).map(x=>x/2), W=D(D(D(gaps(O)))), wheel=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const out=(a,b,c,d)=>Math.abs(Math.abs(Math.abs(d-c)-Math.abs(c-b))-Math.abs(Math.abs(c-b)-Math.abs(b-a)));
const mem=new Map();
function opt(i,s,a,b,c){
 if(i===46)return s===292?0:99;
 if(s+2*(46-i)>292||s+10*(46-i)<292)return 99;
 let K=(((i*293+s)*6+a)*6+b)*6+c;if(mem.has(K))return mem.get(K);
 let d=99;for(let x=1;x<=5;x++)d=Math.min(d,(i>=3&&out(a,b,c,x)!==W[i-3]?1:0)+opt(i+1,s+2*x,b,c,x));mem.set(K,d);return d;
}
const g=[],pos=[0],R=[];
function dfs(s,m,k){
 const i=g.length;if(k+opt(i,s,g[i-3]??0,g[i-2]??0,g[i-1]??0)>8)return;
 if(i===46){if(wheel.every(p=>new Set(pos.map(x=>x%p)).size<p))R.push([null,k,[...pos]]);return;}
 for(let x=1;x<=5;x++){
  const z=s+2*x;if(z>292)continue;
  const n=m.map((a,j)=>a&~(1<<(z%wheel[j])));if(!n.every(Boolean))continue;
  const b=i>=3&&out(g[i-3],g[i-2],g[i-1],x)!==W[i-3];
  g.push(x);pos.push(z);dfs(z,n,k+Number(b));g.pop();pos.pop();
 }
}
dfs(0,wheel.slice(0,4).map(p=>((1<<p)-1)^1),0);
const hist={};for(const [,k] of R)hist[k]=(hist[k]??0)+1;
if(JSON.stringify(hist)!==JSON.stringify({0:2,2:5,3:5,4:7,5:13,6:23,7:22,8:51}))throw Error(JSON.stringify(hist));
const words=R.map(([,k,p])=>D(D(D(gaps(p))))), targ=R.map(([,k])=>k===0);
const near=(a,b)=>a.reduce((s,v,j)=>s+Number(v!==b[j]),0);
const vals=W.map((w,j)=>[...new Set(words.map(q=>q[j]))].filter(v=>v!==w).sort((a,b)=>a-b));
const q=[...W], base=words.map(w=>4-near(w,W)), d=[...base], profiles=new Map();
const move=(j,v,sgn)=>{for(let i=0;i<words.length;i++)d[i]+=sgn*(Number(words[i][j]!==W[j])-Number(words[i][j]!==v));};
function init(start,k){
 let max=-Infinity;for(let i=0;i<d.length;i++)if(!targ[i])max=Math.max(max,d[i]);
 if(max>=0){const key=d.map(x=>x<0?"x":x).join("");if(!profiles.has(key))profiles.set(key,{d:[...d],q:[...q]});}
 if(k<=0||max < -k)return;
 for(let j=start;j<q.length;j++) for(let v of vals[j]){q[j]=v;move(j,v,1);init(j+1,k-1);move(j,v,-1);q[j]=W[j];}
}
init(0,4);
const norm=v=>Math.max(-1,v),dom=(a,b)=>a.every((v,i)=>norm(v)<=norm(b[i]));
const score=a=>a.reduce((s,v)=>s+Math.max(0,v+1),0);
const all=[...profiles.values()].sort((a,b)=>score(b.d)-score(a.d)), keep=[];
for(const P of all)if(!keep.some(Q=>dom(P.d,Q.d)))keep.push(P);
if(all.length!==2196||keep.length!==242)throw Error("profiles");
const full=R.map(([,k,p])=>{const a=gaps(p);return [...a,...D(a),...D(D(a)),...p.slice(1)];});
const X={R,reports:full[0].map((_,i)=>full.map(q=>q[i]))};
const certify=(function certify(P,x,K){
 const ids=P.d.flatMap((v,i)=>v>=0?[i]:[]);
 const targ=ids.map(i=>x.R[i][1]===0), D0=ids.map(i=>P.d[i]);
 const groups=new Map();
 for(const r of x.reports){
  const a=[], raw=ids.map(i=>r[i]);
  for(const v of raw)if(!a.includes(v))a.push(v);
  if(a.length<2)continue;
  const h=raw.map(v=>a.indexOf(v)), key=h.join(",");
  if(!groups.has(key))groups.set(key,{h,lim:0,raw});
  groups.get(key).lim++;
 }
 const G=[...groups.values()], U=G.map(g=>g.lim), memo=new Map();
 const pairs=ids.map((_,i)=>ids.map((_,j)=>G.flatMap((g,l)=>g.h[i]!==g.h[j]?[l]:[])));
 let nodes=0;
 function visit(d,k){
  nodes++;const tt=[],rr=[];
  for(let i=0;i<d.length;i++)if(d[i]>=0)(targ[i]?tt:rr).push(i);
  if(!tt.length||!rr.length)return true;
  if(k<=0)return false;
  for(const i of tt){
   const opts=[];
   for(const j of rr){
    const s=pairs[i][j], cap=s.reduce((n,h)=>n+U[h],0),req=d[i]+d[j]+1;
    if(req>k||req>cap)return false;
    opts.push([d[j]+1,s.filter(h=>U[h]>0),cap]);
   }
   opts.sort((a,b)=>b[0]/b[2]-a[0]/a[2]);
   let seen=new Set, bound=d[i];for(const [n,s] of opts)if(s.every(h=>!seen.has(h))){for(const h of s)seen.add(h);bound+=n;}
   if(bound>k)return false;
  }
  const key=d.join(",")+"/"+k+"/"+U.join(",");if(memo.has(key))return memo.get(key);
  const choices=[],live=tt.concat(rr);
  for(let i=0;i<G.length;i++)if(U[i]){
   const h=G[i].h,vals=new Set(live.map(j=>h[j]));if(vals.size===1)continue;
   const opts=[...vals].map(a=>d.map((v,j)=>v<0?-1:v-(h[j]!==a?1:0)));
   const wt=z=>z.reduce((s,v)=>s+Math.max(0,v+1),0);
   opts.sort((a,b)=>wt(b)-wt(a));
   choices.push([i,opts,wt(opts[0]),opts.reduce((s,a)=>s+wt(a),0)]);
  }
  choices.sort((a,b)=>a[2]-b[2]||a[3]-b[3]);
  for(const [i,opts] of choices){
   U[i]--;const ok=opts.every(z=>visit(z,k-1));U[i]++;
   if(ok){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 return [visit(D0,K),nodes,memo.size];
});
const exact=P=>P.q.every((v,i)=>v===W[i]);
const others=keep.filter(P=>!exact(P));
const unusual=all.filter(P=>!exact(P)&&!others.some(Q=>dom(P.d,Q.d)));
if(unusual.length!==1)throw Error("only one exception to nonexact dominance");
for(const P of [...others,...unusual])if(!certify(P,X,13)[0])throw Error("nonexact 13");
if(!certify({d:base.map(v=>v-1)},X,9)[0])throw Error("generic-only");
if(!certify({d:base},X,14)[0] || certify({d:base},X,13)[0])throw Error("exact frame");
console.log("128 tapes; 2196 non-generic ambiguous profiles; 242 maximal; exact row alone needs 14");
