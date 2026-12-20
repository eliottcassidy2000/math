# The last 26-lane five-erasure profile is all eight

Any 26-lane bank surviving five erasures must have all nine named rows of weight eight. Existence in this last profile remains open.

No name weighs below six. If one weighs six, the other eight names are disjoint from it and occupy at most 20 sites. Puncturing another named support leaves dimension seven, distance at least six, and at most 14 sites, below the Griesmer bound 15. Every name also weighs at most nine, because its dimension-eight distance-six residual requires length at least 17 ([Li–Shi, Table A6](https://www.mdpi.com/2227-7390/13/15/2491)). For profiles (a,b,c) of weights 7,8,9, balance the 63+b+2c incidences over 26 sites to lower-bound total pair intersection, and upper-bound it by 36+binomial(b+c,2)+binomial(c,2). This leaves 16 profiles. The [quadratic seam](https://github.com/eliottcassidy2000/math/blob/8e1689b7c4a030a7fa5d951f765485d2e1440f28/research/gauss-elliptic-five-erasure-quadratic-seam.md) excludes (0,0,9) and (0,1,8).

## QR replay: the other twelve profiles with a nine

Pin a nine. Its exterior is the unique [17,8,6] code, all even. Hence intersection with *every* nine has parity equal to the other row's weight. Choose a low name as second pivot and normalize its exterior QR orbit and interior size. Apply the pair-deficit and column-load ceilings, both obtained by convex balancing (for a fixed column load d, spread the remaining incidences over 25 sites). In (0,2,7) the two eights meet once by the quadratic seam. Keep both lifts of each subset XOR for each new named comparison. Interchange only interior sites with identical earlier membership signatures; outside selector order is unaffected. No branch reaches depth seven, where depth does not include the primary nine.

```js

const D=[0];for(let j=0;j<8;j++)D.push(...D.map(y=>y^(843<<j)));
const PC=new Uint8Array(1<<17);for(let i=1;i<PC.length;i++)PC[i]=1+PC[i&(i-1)];
const OUT=(1<<17)-1,R=511<<17,w=x=>PC[x&OUT]+PC[x>>>17];
const inv=new Map(D.map((d,i)=>[d,i]));
if(inv.size!==256||Math.min(...D.slice(1).map(w))!==6)throw Error("QR");
const M=[];
for(let a=1;a<17;a++)for(let b=0;b<17;b++){
 const P=Array.from({length:17},(_,j)=>(a*j+b)%17);
 const f=x=>P.reduce((y,v,j)=>y|(((x>>j)&1)<<v),0);
 if(D.every(d=>inv.has(f(d))))M.push(f);
}
const opt=D.filter(d=>d&&!M.some(f=>f(d)<d));
const profiles=[[0,2,7],[1,1,7],[2,0,7],[1,0,8],[0,3,6],[1,2,6],[0,4,5],[1,3,5],[0,5,4],[0,6,3],[0,7,2],[0,8,1]];
const all=[];
for(let t=1;t<256;t++)for(let b=0;b<512;b++){
 const wt=PC[D[t]]+PC[b];
 if(wt>=7&&wt<=9&&PC[b]<=wt-6)all.push({t,u:D[t]|(b<<17),b,wt});
}
const ans=[];
for(const counts of profiles){
 const [a,b,c]=counts,s=7*a+8*b+9*c,up=36+(9-a)*(8-a)/2+c*(c-1)/2;
 const bal=(n,k)=>{const q=Math.floor(n/k),r=n%k;return k*q*(q-1)/2+r*q;};
 const budget=up-bal(s,26), min=a?7:8, stats=Array(9).fill(0),sol=[],pivs=[];
 const cap=Array.from({length:10},(_,d)=>d).filter(d=>d*(d-1)/2+bal(s-d,25)<=up).at(-1);
 function pair(u,v){
   const a=w(u),b=w(v),h=w(u&v);
   if(h>Math.min(a,b)-6)return false;
   if(a===9&&h%2!==b%2||b===9&&h%2!==a%2)return false;
   if(c===7&&a===8&&b===8&&h!==1)return false;
   return true;
 }
 for(const d of opt) {
  const wt=min-PC[d];if(wt<0||wt>min-6)continue;
  const p=d|(((1<<wt)-1)<<17),t=inv.get(d);
  if(!pair(R,p))continue;
  pivs.push(d);
  const seen=new Uint8Array(256);seen[0]=seen[t]=1;
  const init=[...counts];init[2]--;init[min-7]--;
  function go(B,W,T,C,sl,left){
   const dep=B.length;stats[dep]++;
   if(dep===8){sol.push([R,...B]);return;}
   const sig=Array.from({length:9},(_,j)=>B.reduce((u,v,i)=>u|(((v>>>(17+j))&1)<<i),0));
   const lo=sig.map((u,j)=>sig.slice(0,j).reduce((v,z,i)=>v|(z===u?1<<i:0),0));
   for(let i=0;i<C.length;i++){
    const {t,u,b,wt}=C[i];
    if(!left[wt-7]||seen[t]||lo.some((m,j)=>(b>>j&1)&&(m&~b)))continue;
    let s=sl-(wt-6-PC[b]);for(const v of B)s-=Math.min(w(v),wt)-6-w(v&u);
    if(s<0)continue;
    let loadok=true;
    for(let z=u;z;z&=z-1){const j=z&-z;if(B.reduce((c,x)=>c+ +(!!(x&j)),+(!!(R&j)))>=cap){loadok=false;break;}}
    if(!loadok)continue;
    let ok=true,V=[],U=[];
    for(let j=0;j<W.length;j++){
     const x=W[j],y=x^u;
     if(x&&Math.min(w(x&~u),w((x^R)&~u))<6){ok=false;break;}
     if(PC[y&OUT]===6&&(!(y>>>17)||(y>>>17)===511)){ok=false;break;}
     if(B.some(v=>Math.min(w(y&~v),w((y^R)&~v))<6)){ok=false;break;}
     V.push(y);U.push(T[j]^t);
    }
    if(!ok)continue;
    for(const j of U)seen[j]=1;
    const l=[...left];l[wt-7]--;
    go([...B,u],[...W,...V],[...T,...U],C.slice(i+1).filter(x=>l[x.wt-7]&&!seen[x.t]&&pair(x.u,u)),s,l);
    for(const j of U)seen[j]=0;
   }
  }
  go([p],[0,p],[0,t],all.filter(x=>x.t!==t&&init[x.wt-7]&&pair(x.u,p)),budget-(min-6-wt),init);
 }
 ans.push({counts,cap,pivs,budget,stats,sol});
}

if(ans.some(x=>x.sol.length||x.stats[7]||x.stats[8])||
 String(ans.map(x=>x.stats[6]))!=="621,46,42,46,806,42,849,0,651,765,559,264") throw Error("26 with a nine");
console.log(ans);
```

## One seven and eight eights: two 2-factors and a triangle decomposition

The incidence inequalities tie. Columns all have load two or three, and all pairs reach their caps. The seven meets the other names a total of eight times on seven sites, so its support has one triple column and six double columns. The two eights on its triple are marked. Outside the seven there are 18 triples and one double. On each eight's seven outside sites its total intersection is 14, except the marked pair each need 13. Thus the unique exterior double is the marked pair, and no exterior triple contains both marks.

The six triples through either mark make a simple 2-regular graph on the six ordinary names, since each ordinary name meets that mark twice in the exterior. Without loss the first graph is a six-cycle or two triangles. Subtract both 2-factors from twice K6; what remains must decompose into six distinct triangles. All 32 and 12 completions, respectively, fail the named distance test. No completion has more than two eligible names. This combines a degree-two cycle decomposition, a divisor-board-style incidence count, and named QR projection tests.

```js

const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const P=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)P.push([i,j]);
const G=[];for(let m=0;m<1<<15;m++)if(pc(m)===6){
 const d=Array(6).fill(0);for(let k=0;k<15;k++)if(m>>k&1){d[P[k][0]]++;d[P[k][1]]++;}
 if(d.every(x=>x===2))G.push(m);
}
const edge=(i,j)=>P.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
const graph=cycles=>cycles.reduce((s,C)=>C.reduce((z,i,k)=>z|(1<<edge(i,C[(k+1)%C.length])),s),0);
const T=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)T.push({v:(1<<i)|(1<<j)|(1<<k),e:[edge(i,j),edge(i,k),edge(j,k)]});
const ans=[];
for(const g of [graph([[0,1,2,3,4,5]]),graph([[0,1,2],[3,4,5]])]){
 const rec={g,done:0,ambient:0,best:0,win:[]};
 for(const h of G){
  const n=P.map((_,k)=>2-(g>>k&1)-(h>>k&1));
  function go(st,sel){
   if(sel.length===6){
    if(n.some(Boolean))return;
    const C=[(1<<8)|192,192,...Array.from({length:6},(_,i)=>256|(1<<i))];
    for(let k=0;k<15;k++)for(const [z,b] of [[g,64],[h,128]])if(z>>k&1)C.push(b|(1<<P[k][0])|(1<<P[k][1]));
    C.push(...sel.map(x=>T[x].v));rec.done++;
    const W=Array.from({length:512},(_,u)=>C.reduce((v,r,j)=>v|((pc(u&r)&1)<<j),0));
    if(Math.min(...W.slice(1).map(pc))<7)return;rec.ambient++;
    let ok=0;for(let i=0;i<9;i++)if(W.every((v,t)=>!t||t===(1<<i)||pc(v&~W[1<<i])>=6))ok++;
    if(ok>rec.best)rec.best=ok;if(ok===9)rec.win.push(C);return;
   }
   for(let i=st;i<T.length;i++){
    const {e}=T[i];if(e.some(k=>n[k]===0))continue;
    for(const k of e)n[k]--;
    go(i+1,[...sel,i]);
    for(const k of e)n[k]++;
   }
  }
  go(0,[]);
 }
 ans.push(rec);
}

if(String(ans.map(x=>x.done))!=="32,12"||ans.some(x=>x.win.length||x.best!==2))throw Error("one-seven profile");
console.log(ans);
```
