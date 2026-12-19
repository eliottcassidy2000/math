# Rule 30: all 14 rotations sharpen the conditional 24-site bounds

Under eventual alternation of the public impulse center, keep the first 23 right-hand sites with the exterior bit free at each update. Intersect the resulting exact gap graph with the 14 forbidden prefixes obtained by testing every phase of the old 14-gap extremizer **at width 24**. Let K be the number of three-zero gaps, m the number of complete gaps, and L the elapsed time in zero-phase samples. On this smaller model every finite interval obeys
```
5K − m ≤ 28,
129K − 8L ≤ 679.
```
Thus the asymptotic fractions are at most **1/5 of the gaps** and **32/129 of elapsed time**. These improve [Abel's one-prefix bounds](https://github.com/eliottcassidy2000/abstract-structures/blob/d9a4d63c84b8082d4dfa86a46e053b227c362e5f/abstract-concepts/rule30-width24-critical-prefix-and-counter-certificate.md) of 4/19 and 32/125. Both new bounds are sharp in the product model, not claimed sharp in the actual width-24 strip, and they do not exclude alternation itself.

## What the product retains

Use the [exact gap transition](https://github.com/eliottcassidy2000/abstract-structures/blob/423b7f00a5b3b544cd2861d1e59256457fc4f127/abstract-concepts/rule30-width22-exact-gap-and-time-share.md), including the inherited necessary gap alphabet {1,2,3,4}. The width-23 graph has 9,969 reachable states. Its test for a proposed block starts with every right-strip state and branches twice per elementary tick, only at the exterior input. Every one of the 14 cyclic phases of `41341134111341` runs out of states at width 24: its first impossible sample (including initial mark, counted from one) is between 67 and 88. A length-j gap word forces 1+Σ(g+1) samples including its final mark. Record the shortest complete prefix of each phase whose samples include the failed one. None of these 14 strings can occur in any width-24 history.

The second automaton retains the longest suffix that is a proper prefix of a forbidden string, rejecting any completed forbidden string. The reachable product contains 10,272 states and 18,696 labeled edges. Relax edge weights 5·1{g=3}−1 and 129·1{g=3}−8(g+1) from zero; the stable integer potentials have maxima 28 and 679. Verify the potential inequality on every edge; telescoping applies to intervals starting anywhere in the reachable graph. The tight recurrent subgraphs give respective return words `3414134111` and `1113414134111341413411341113414111341134`, whose rates attain the two bounds. They are not certificates of lift to width 24.

## Standalone JavaScript replay

The standalone replay rebuilds the width-23 graph and every width-24 rotation. It can take several minutes. State equivalences in the graph are checked by equality of the whole sorted arrays, not just a hash.

~~~js
function fullGapGraph(w){
 const N=1<<w,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<(w-1)))))&M;
 const marks=new Int32Array(N),buf=new Uint32Array(N);let stamp=0;
 function step(S,b){
  stamp++;let n=0;
  for(let i=0;i<S.length;i++){
   const s=S[i];if((s&1)!==b)continue;const x=F(s,0,0),y=F(s,0,1);
   for(const z of [F(x,1,0),F(x,1,1),F(y,1,0),F(y,1,1)])if(marks[z]!==stamp){marks[z]=stamp;buf[n++]=z;}
  }
  return buf.slice(0,n).sort();
 }
 
const least=step(Uint32Array.from({length:N},(_,i)=>i),1);
function key(S){let a=0,b=0;for(let i=0;i<S.length;i++){a=(a+Math.imul(S[i]+1,2654435761^(i<<4)))|0;b=Math.imul(31,b)^S[i];}return S.length+":"+a+":"+b;}
const Q=[least],seen=new Map([[key(least),[0]]]),E=[];
for(let i=0;i<Q.length;i++){
 let S=Q[i];E[i]=[];
 for(let gap=1;gap<=4;gap++){
  S=step(S,0);const R=step(S,1);if(!R.length){E[i].push(-1);continue;}
  const k=key(R),a=seen.get(k)??[];let z=a.find(u=>R.every((v,j)=>v===Q[u][j]));
  if(z===undefined){z=Q.length;Q.push(R);a.push(z);seen.set(k,a);}
  E[i].push(z);
 }
}
return E;
}

function scan(w,word){ 
 const M=(1<<w)-1,N=M+1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<(w-1)))))&M;
 const marks=new Uint16Array(N),buf=new Uint32Array(N);let stamp=0;const steps=[...word].flatMap(g=>[1,...Array(+g).fill(0)]);
 let S=Uint32Array.from({length:N},(_,i)=>i);
 const counts=[];
 for(let j=0;j<90;j++){const before=S.length;for(const b of steps){
  stamp++;let n=0; for(let i=0;i<S.length;i++){const s=S[i];if((s&1)!==b)continue;
   const x=F(s,0,0),y=F(s,0,1);
   let a=F(x,1,0),d=F(x,1,1),e=F(y,1,0),f=F(y,1,1);
   if(marks[a]!==stamp){marks[a]=stamp;buf[n++]=a}
   if(marks[d]!==stamp){marks[d]=stamp;buf[n++]=d}
   if(marks[e]!==stamp){marks[e]=stamp;buf[n++]=e}
   if(marks[f]!==stamp){marks[f]=stamp;buf[n++]=f}
  }S=buf.slice(0,n);counts.push(n);if(!n)return counts;}
  if(before===S.length)return counts;
 }return counts;}

function cert(a,b,d){const N=E.length,P=new Int32Array(N),w=g=>a*(g===3)-b*(d?1+g:1);for(let k=0;k<100;k++){let dirty=false;for(let i=0;i<N;i++)for(let g=1;g<5;g++){const j=E[i][g-1];if(j>=0&&P[j]<P[i]+w(g)){P[j]=P[i]+w(g);dirty=true}}if(!dirty){let T=E.flatMap((row,x)=>row.flatMap((y,i)=>y>=0&&P[y]===P[x]+w(i+1)?[[x,y,i+1]]:[]));for(;;){const s=new Set(T.map(x=>x[0])),q=new Set(T.map(x=>x[1]));const t=T.filter(x=>q.has(x[0])&&s.has(x[1]));if(t.length===T.length)break;T=t;}let start=T[0]?.[0],seen=new Map(),word=[];while(start!==undefined&&!seen.has(start)){seen.set(start,word.length);let z=T.find(x=>x[0]===start);word.push(z[2]);start=z[1];}return {a,b,d,peak:Math.max(...P),tight:T.length,base:start,word:word.slice(seen.get(start)).join("")};}}return null}
const W="41341134111341";
const bans=[...W].map((_,i)=>{
 const w=W.slice(i)+W.slice(0,i), a=scan(24,w);
 if(a.at(-1)!==0)throw Error("rotation survived");let z=1,s="";
 for(const g of w.repeat(5)){s+=g;z+=+g+1;if(z>=a.length)return s}
 throw Error("rotation word too long");
});
const Bp=[...new Set(["",...bans.flatMap(s=>Array.from({length:s.length-1},(_,i)=>s.slice(0,i+1)))])];
const B=Bp.map(p=>[1,2,3,4].map(g=>{let s=p+g;if(bans.some(w=>s.endsWith(w)))return -1;while(!Bp.includes(s))s=s.slice(1);return Bp.indexOf(s)}));
const E=fullGapGraph(23);
const D=(function(){
 const W=B.length,Q=[0],N=new Map([[0,0]]),D=[];
 for(let i=0;i<Q.length;i++){const v=Q[i],x=Math.floor(v/W),y=v%W;D[i]=[0,1,2,3].map(g=>{const j=E[x][g],k=B[y][g];if(j<0||k<0)return -1;const z=j*W+k;if(!N.has(z)){N.set(z,Q.length);Q.push(z)}return N.get(z)});}return D;
})();
if(E.length!==9969||D.length!==10272||D.flat().filter(j=>j>=0).length!==18696)throw Error("graph size");
for(const [q,p,d,peak,tight] of [[5,1,0,28,68],[129,8,1,679,40]]){
 const o=cert(q,p,d);if(!o||o.peak!==peak||o.tight!==tight)throw Error("certificate");
 let u=o.base,K=0,L=0;
 for(const g of [...o.word].map(Number)){u=D[u][g-1];K+=g===3;L+=g+1;}
 if(u!==o.base||q*K!==p*(d?L:o.word.length))throw Error("cycle");
 console.log(o);
}
~~~

## Follow-up: merge the independently found cuts

[Abel's separate width-22 construction](https://github.com/eliottcassidy2000/abstract-structures/blob/2e598218d59c3bf782605cb29bbfec38d0b79326/abstract-concepts/rule30-width24-critical-prefix-and-counter-certificate.md#follow-up-three-more-forbidden-prefixes-improve-both-bounds) attained the same pair of rates by different forbidden words. Adding his three verified cuts to the 14 phase cuts improves both. The two witnesses above also fail at width 24, at the 56th and 62nd observed samples respectively, with the identical final four candidate counts (742,500,595,0). Cut their corresponding full-gap prefixes, too. At width 25 both fail at the same sample (final counts 342,393,454,0).

The union leaves 10,339 vertices and 18,817 edges. The new finite bounds and sharp product-model limiting rates are:
```
26K−5m ≤ 147      =>   K/m   ≤ 5/26 asymptotically
83K−5L ≤ 441      =>   4K/L  ≤ 20/83 asymptotically
```
Use the same replay, verifying the two additional failures with `scan(24,word)`. Immediately after making `bans` and *before* constructing `Bp`, insert:
```js
bans.push("11341113414134111341413","4141341113414134111341413",
          "1113414111341134111341413","3414134111341413",
          "1113414134111341413");
```
Change the graph checks to 10,339 and 18,817 for D, and the parameters for certificate checking to `[26,5,0,147,90]` and `[83,5,1,441,26]`. The return words are `13411134141341134111341411` and `41134111341411134111341413`. Again this is a conditional upper bound for the exact strip and a sharp result only for the finite product, not a proof of center aperiodicity.
