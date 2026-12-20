# A sharp 23-test wheel for 191 local seams and the unrestricted rooted seed

The [23-test shared wheel](https://github.com/eliottcassidy2000/math/blob/e76e009db21503a0bdee9fccde71c58a0940eac3/research/lagrange-gilbreath-shared-wheel-191-seams-and-global-two-edits.md) was initially certified only for the 191 local seams and *two-edit* alternatives to the rooted tape. Shannon's [nine-prime decision-diagram theorem](https://github.com/eliottcassidy2000/math/blob/7f7a94e9d3ed66d90211ab5f458783d21478ce22/research/shannon-gilbreath-row110-optimal-nine-prime-panel-decision-diagram.md) removes the edit restriction for a subpanel of **12** of those optimal shared panels. Since adding tests only eliminates paths, each of those 12 certifies the exact full row 110, safe earlier leading wall and binary row 112, without any exact magnitude or checkpoint prime on the rooted fixture.

An example joint panel is

    {3,5,7,11,13,23,29,31,37,41,43,47,59,67,229,313,761,859,1223,1259,1409,1567,2593}.

Keep the 17-prime core from the shared-wheel theorem and choose one each from {41,367,809}, {859,2153}, and {1259,2137}. Fix the remaining three choices at 1409, 761 and 1223. This gives 12 distinct panels of size 23. Every one contains Shannon's certified rooted subpanel {3,5,13,43,47,67,761,1223,1409} and is among the previously verified local panels. We do not claim the other 132 two-edit panels fail, or that they all pass, under the unrestricted rooted model.

**Optimality is unconditional for this joint corpus.** Any panel covering arbitrary rooted paths must cover each of the four named false two-edit paths used in the earlier lower bound. Their four complete rejecting-prime lists and the 19 local witness lists are pairwise disjoint, so every joint panel has at least 23 tests even if 3 and 5 are not required in advance. The local rejection list {2593,2791} forces largest prime at least 2593. The 12 displayed panels attain both lower bounds.

## Independent rooted replay

The separate JS check forms the linked position DAG with only the nine rooted test primes, cuts it at singleton position layers, and makes each intervening path choice one variable. Raw gaps are exact multiway functions of those variables. Each difference cell applies absolute difference pointwise, making branches with the same result collapse. The check independently reproduces Shannon's counts: 69,348 nonconstant raw gaps, 72 nonconstant cells at row 90, 19 at row 100, and zero at row 110. Exactly 26,110 nonsingleton path variables were used. The arithmetic certifies the finite rooted and local fixtures, not further renewal.

```js
function build(){function sparse(lo,hi,allowed,first=3,last=null){
 const n=lo.length,L=[Int32Array.of(0)];let base=first,most=1,visits=1;
 for(let t=0;t<n;t++){
   base+=2*lo[t];const u=hi[t]!==lo[t],old=L[t],cand=[];
   for(let r of old){
      if(cand.at(-1)!==r&&allowed[base+4*r])cand.push(r);
      if(u&&allowed[base+4*(r+1)])cand.push(r+1);
   }
   L.push(Int32Array.from(cand));most=Math.max(most,cand.length);visits+=cand.length;
   if(cand.length===0||visits>12000000)throw Error(['frontier',t,cand.length,visits]);
 }
 let back=new Array(n+1),bnd=[];let live=new Set(last===null?L[n]:[(last-base)/4]),force=0,ambiguity=0,pairs=0;
 back[n]=Int32Array.from(live);if(live.size===1)bnd.push(n);if(live.size===1&&!L[n].includes([...live][0]))throw Error('endpoint unreach');
 for(let t=n-1;t>=0;t--){
   const next=new Set, u=hi[t]>lo[t];let a=false,b=false;
   for(const k of L[t]){if(live.has(k)){a=true;next.add(k);}if(u&&live.has(k+1)){b=true;next.add(k);}}
   if(u&&(!a||!b)){force++;if(a)hi[t]=lo[t];else if(b)lo[t]=hi[t];else throw Error('no transition');}
   if(a&&b)ambiguity++;
   live=next;back[t]=Int32Array.from(live);if(live.size===1)bnd.push(t);
 }
 return {force,ambiguity,most,visits,lastStates:L[n].length,bnd:bnd.reverse(),back};
}
function fixture(N=262144){
 const T=new Uint8Array(3700000),P=[];
 for(let p=2;p<T.length&&P.length<N+2;p++)if(!T[p]){P.push(p);for(let k=p*p;k<T.length;k+=p)T[k]=1;}
 P.shift();if(P.at(-1)!==3681151)throw Error('sieve');
 const lo=Uint8Array.from({length:N},(_,i)=>{let x=(P[i+1]-P[i])/2;return x<3?x:x-(((x-3)&2)?2:0)}),hi=lo.map(x=>x<3?x:x+2);
 return {lo,hi};
}
function mdd(panel){
 const {lo,hi}=fixture(),N=lo.length,top=3+2*hi.reduce((a,b)=>a+b,0),allowed=new Uint8Array(top+1).fill(1);
 for(const p of panel)for(let x=2*p;x<=top;x+=p)allowed[x]=0;
 const {bnd,back}=sparse(lo.slice(),hi.slice(),allowed);
 if(bnd.at(-1)!==N)throw Error("non-singleton terminal");
 let nodes=[],maps=[],domains=[],row=new Uint32Array(N);
 function make(v,ch){
  if(ch.every(x=>x===ch[0]))return ch[0];
  const k=ch.join(","),m=maps[v];let id=m.get(k);if(id!==undefined)return id;
  id=256+nodes.length;nodes.push([v,ch]);m.set(k,id);return id;
 }
 for(let b=1;b<bnd.length;b++){
  let i=bnd[b-1],j=bnd[b],options=[],word=[];
  function walk(k,h){
   if(k===j){options.push(word.slice());return;}
   for(let e=0;e<=+(lo[k]!==hi[k]);e++)if(back[k+1].includes(h+e)){word.push(lo[k]+2*e);walk(k+1,h+e);word.pop();}
  }
  walk(i,back[i][0]);
  let v=maps.length;
  if(options.length>1){maps.push(new Map());domains.push(options.length);}
  for(let r=i;r<j;r++)row[r]=options.length===1?options[0][r-i]:make(v,options.map(w=>w[r-i]));
 }
 let memo=new Map();
 const val=x=>x<256?Infinity:nodes[x-256][0];
 function fold(x,y){
  if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);if(x>y)[x,y]=[y,x];
  let a=memo.get(x), hit=a?.get(y);if(hit!==undefined)return hit;
  const vx=val(x),vy=val(y),v=Math.min(vx,vy);
  let u=make(v,Array.from({length:domains[v]},(_,i)=>fold(vx===v?nodes[x-256][1][i]:x,vy===v?nodes[y-256][1][i]:y)));
  if(!a){a=new Map();memo.set(x,a);}a.set(y,u);
  return u;
 }
 function vmax(x){return x<256?x:Math.max(...nodes[x-256][1].map(vmax));}
 const stats=[];let bits=domains.reduce((s,x)=>s+Math.log2(x),0);
 for(let t=0;t<=112;t++){
  if(vmax(row[0])>1)throw Error("wall "+t);
  if(t===0||t>=90&&t%10===0||t===112)stats.push([t,row.filter(x=>x>=256).length,nodes.length]);
  if(t===110&&row.some((x,i)=>x>(i%2?1:2)))throw Error("seed");
  if(t===112&&row.some(x=>x>1))throw Error("reset");
  if(t<112){const r=new Uint32Array(row.length-1);for(let i=0;i<r.length;i++)r[i]=fold(row[i],row[i+1]);row=r;memo.clear();}
 }
 return {stats,variables:domains.length,bits,amb:stats[0][1]};
}
return mdd;}
const a=build()([3,5,13,43,47,67,761,1223,1409]);
if(a.stats.map(x=>x[1]).join()!=="69348,72,19,0,0"||a.variables!==26110)throw Error(a);
```
