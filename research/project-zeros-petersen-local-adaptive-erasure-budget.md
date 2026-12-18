# One known erasure: five reads, with a singleton available only under feedback

In the [redesigned two-local Petersen observer](./project-zeros-petersen-redesigned-local-fault-observer.md), replace one possible wrong answer with one known erasure. Both fixed and adaptive observers need exactly five reads, and can attain that with at most two physical touches per flag. But the five-read fixed bank cannot include a singleton query, whereas a five-read adaptive observer can start with one, without repeating any query on a branch.

For the adaptive lower bound, erase its first read. There are still ten states, needing at least four binary reads. One touch per flag would fail: some pair of states differs only at that flag, so their sole separating report can be erased. For a fixed bank every individual flag needs degree at least two because singleton differences occur. With five queries, all edges must therefore be pairs and all degrees two; the ordinary five-cycle attains this since every live difference is a proper nonempty subset of the five flags and its cut has size at least two.

The adaptive replay below keeps sets of candidates before and after the erasure has been spent. A known erasure moves the former set to the latter without filtering any bit values; binary answers filter both. It constructs a tree rooted at a singleton, then tests all rows and erasure positions, including no erasure. Unlike the one-lie case, feedback does not save reads here. It changes which physical queries can be used at the exact same budget.

```js
function solve(fault,N,cap,repeat){
const T=[3,6,12,24,17,11,22,13,26,21],U=1023;
const wt=i=>i.toString(2).replaceAll("0","").length;
const E=Array.from({length:31},(_,i)=>i+1).filter(x=>wt(x)<=2);
const P=E.map(e=>T.reduce((s,x,i)=>s|(wt(x&e)%2<<i),0)),memo=new Map;
function rec(a,b,n,t,q){
 if(wt(a|b)<=1)return true;
 if(!n||(fault==="erase"?wt(a|b)>2**n||wt(a)>2**(n-1):(n+1)*wt(a)+wt(b)>2**n))return null;
 let key=[a,b,n,t,q].join();if(memo.has(key))return null;
 for(let i=0;i<E.length;i++){if(!repeat&&(q>>i&1))continue;const e=E[i];let tt=t.slice(),ok=true;for(let j=0;j<5;j++)if(e>>j&1&&++tt[j]>cap){ok=false;break;}if(!ok)continue;let m=P[i],qq=q|1<<i;
 let z=rec(a&~m,(b&~m)|(fault==="lie"?a&m:0),n-1,tt,qq);if(!z)continue;
 let o=rec(a&m,(b&m)|(fault==="lie"?a&~m:0),n-1,tt,qq);if(!o)continue;
 let x=fault==="erase"?rec(0,a,n-1,tt,qq):true;if(!x)continue;
 return [e,z,o,x];
 }
 memo.set(key,true);return null;
}
return rec(U,0,N,[0,0,0,0,0],0);
}
const T=[3,6,12,24,17,11,22,13,26,21],w=x=>x.toString(2).replaceAll("0","").length;
const root=solve("erase",5,2,false);
if(!root||root[0]!==1||solve("erase",4,2,false))throw Error("budget");
for(const x of T)for(let erased=0;erased<=5;erased++){
 let u=root,seen=new Set,h=0,S=T.slice(),cnt=[0,0,0,0,0];
 while(u!==true){
  let [e,...next]=u;
  if(seen.has(e)||w(e)>2||++h>5)throw Error("query cap");seen.add(e);
  for(let j=0;j<5;j++)if(e>>j&1&&++cnt[j]>2)throw Error("touch cap");
  const a=w(x&e)%2;
  if(h===erased)u=next[2];else{S=S.filter(v=>w(v&e)%2===a);u=next[a];}
 }
 if(S.join()!==String(x))throw Error("ambiguous");
}
```
