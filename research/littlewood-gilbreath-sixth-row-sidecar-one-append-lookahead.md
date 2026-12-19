# One-append lookahead drops another 545 sixth-row bits

The [five-row-only certificate](https://github.com/eliottcassidy2000/math/blob/d48e93ffff85f05cb4b08e2d9b6865024d04b280/research/hadamard-gilbreath-five-row-exact-reset-90.md) resets at depth 90. If the earlier depth-86 reset matters, one can compress the [3,304-bit sixth-row sidecar](https://github.com/eliottcassidy2000/math/blob/f3b8bd7d1b3567d25ad60fc944b18e472718e5d5/research/littlewood-gilbreath-five-rows-sparse-sixth-binary-reset.md) to **2,759 raw bits**, still all from row six, with the same five full rows.

A previously necessary bit rejects some exact integer diagonals right now. Temporarily allow all those rejected states, and check whether any could survive the next append. There are two safe ways to omit the current bit:
1. Every such state dies from the next five mandatory rows alone.
2. Every such state dies once the next sixth-row bit is also read; retain that next report.

The second rule is used only if the old schedule already has a report at the next cut. Because the two possible sixth-row residues are r and -r after measuring the fifth row, that retained bit enforces the full sixth color even against new candidates that were not in the reference frontier. This matters: merely relying on the next *bit location* without the sign lemma would not justify the shortcut.

The two rules give a path optimization: dropping a bit of the second type forbids dropping its successor; dropping a bit of the first type adds no constraint. The exact maximum in this one-step deletion policy is **545**, 167 of which need the next bit. The separate sparse-only scan measures just the selected addresses and found no hot off-wall depth-86 state, not even in a short prefix. This is not a lower bound for arbitrary reset observers. Startup at depth 86 is still furnished separately by the cut-45 threshold.

```js
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=86, P=[3,5,7], actual=primePanel();
const step=(d,u)=>{const f=[u];for(let j=0;j<Math.min(d.length,D);j++)f.push(Math.abs(f[j]-d[j]));return f;};
function scan(bank=null){
 const chosen=[], hot=[], dead5=[],dead6=[];let peak=0,a=[],live=[[]];
 for(let n=1;n<=N;n++){
  a=step(a,actual[n-1]);const out=new Map(), signs=new Set(), nextA=n<N?step(a,actual[n]):null;let alive5=false,alive6=false;
  for(const d of live)feed:for(let u=a[0]&7||8;u<=36;u+=8){
   const f=[u],h=Math.min(d.length,D);
   for(let j=1;j<=Math.min(h,5);j++){
     const v=Math.abs(f[j-1]-d[j-1]);if(j!==n-1&&((v^a[j])&7))continue feed; f.push(v);
   }
   if(h>=6){
     const v=Math.abs(f[5]-d[5]),m=n===7?0:(v^a[6])&6;f.push(v);
     if(m){
       
       if(!bank){
        signs.add(m);
        if(nextA&&!alive6){
          const lo=nextA[0]&7||8;
          first:for(let w=lo;w<=36;w+=8){
             let x=w;
             for(let j=1;j<=5;j++){x=Math.abs(x-f[j-1]);if(j!==n&&((x^nextA[j])&7))continue first;}
             alive5=true;
             x=Math.abs(x-f[5]);if(n===6||!((x^nextA[6])&7)){alive6=true;break;}
          }
        } else if(!nextA){alive5=true;alive6=true;}
        continue feed;
       }
       const reports=bank[n-1];if(reports.some(r=>r===6?(m===2||m===4):m&r))continue feed;
       throw Error("lost exact frontier");
     }
   }
   for(let j=f.length;j<=h;j++)f.push(Math.abs(f[j-1]-d[j-1]));
   if(n>87&&f[D]>1)hot.push(n);
   out.set(String.fromCharCode(...f),f);
  }
  if(!out.size)throw Error("empty");
  live=[...out.values()];peak=Math.max(peak,live.length);
  const raw=[2,4].find(b=>[...signs].every(m=>m&b));
  const pair=[2,4,6].find(b=>[...signs].every(m=>b===6?(m===2||m===4):m&b));
  chosen.push(!signs.size?[]:pair?[pair]:[2,4]);dead5.push(signs.size>0&&!alive5);dead6.push(signs.size>0&&!alive6);
 }
 return {chosen,hot,peak,dead5,dead6};
}
function verify(B){
 let A=[],L=new Map([["",{d:[],hot:false}]]),peak=1,transient=0;
 for(let n=1;n<=N;n++){
  A=step(A,actual[n-1]);const K=new Map(),b=B[n-1]||0;
  for(const {d,hot} of L.values())feed:for(let u=A[0]&7||8;u<=36;u+=8){
   const f=[u],h=Math.min(d.length,D);
   for(let j=1;j<=Math.min(h,6);j++){
    const v=Math.abs(f[j-1]-d[j-1]);if(j!==n-1&&((v^A[j])&(j<=5?7:b)))continue feed;
    f.push(v);
   }
   if(hot)throw Error("hot prefix survived at "+n);
   for(let j=f.length;j<=h;j++)f.push(Math.abs(f[j-1]-d[j-1]));
   const E=n>87&&f[D]>1;if(E&&n===N)throw Error("last hot");
   const key=String.fromCharCode(...f);
   if(!K.has(key)){K.set(key,{d:f,hot:E});if(E)transient++;}
  }
  L=K;peak=Math.max(peak,L.size);if(!L.size)throw Error("empty");
 }
 return {peak,transient};
}
const r=scan();
const can=r.chosen.map((a,i)=>!!a.length&&(r.dead5[i]||(r.dead6[i]&&!!r.chosen[i+1]?.length)));
const need=can.map((x,i)=>x&&!r.dead5[i]);
const costs=Array.from({length:can.length+1},()=>[0,0]);
for(let i=can.length-1;i>=0;i--){
 costs[i][1]=costs[i+1][0];
 costs[i][0]=Math.max(costs[i+1][0],can[i]?1+costs[i+1][Number(need[i])]:-1);
}
const B=r.chosen.map(x=>x[0]||0);
let pending=0, omitted=0, usesNext=0;
for(let i=0;i<can.length;i++){
 const yes=!pending&&can[i]&&1+costs[i+1][Number(need[i])]===costs[i][0];
 if(yes){B[i]=0;omitted++;if(need[i])usesNext++;}
 pending=Number(yes&&need[i]);
}
const checked=verify(B);
if(omitted!==545||usesNext!==167||B.filter(Boolean).length!==2759||checked.transient)throw Error("census failed");
console.log({omitted,usesNext,bits:B.filter(Boolean).length,checked});

```
