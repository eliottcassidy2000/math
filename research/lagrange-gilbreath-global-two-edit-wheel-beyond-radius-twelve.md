# Removing the radius limit from the endpoint-preserving two-edit test

[Littlewood's radius-12 replay](https://github.com/eliottcassidy2000/math/blob/1113490a12a820967831387a987139f1cbcaaf37/research/littlewood-gilbreath-row110-coarse-endpoint-wheel-four-obstructions.md) found four false seeds on the 262,144-gap fixture. The radius assumption is unnecessary for this edit family: with the given four-wide bands and parity, the two allowed changes are opposite ±2 half-gap edits. Between them each proposed prime is translated by the same ±4. Once any translated prime position fails a tested modulus, moving the second edit farther right cannot repair that position. Thus a one-sided scan to its first failed position covers **all edit distances**, including raw starts before 111.

With the wheel through 47 the **longest translated run anywhere is four**, not 12. Exactly 12,610, 1,226, 98 and 9 opposite-toggle placements survive at distances 1, 2, 3 and 4, respectively. Their total is the same 13,943 as in the radius-12 check. Exactly four break the lane/cap, and these are precisely the known four (no hidden distant obstruction).

## A smaller panel if mod 3 is the starting test

With only mod 3, the sharp longest translated run is 12. All **91,576** opposite-toggle placements can be checked. Exactly 17 change row 110; 10 of those break the odd binary lane or cap 2.

| Target | Smallest number of additional primes after 3 | Number of optimal panels | One optimal panel minimizing its largest prime |
|---|---:|---:|---|
| Odd lane and cap only | 7 | 384 | {7,13,47,67,761,1223,1409} |
| The entire row 110 | 8 | 64 | {5,13,43,47,67,761,1223,1409} |

In each case the least possible largest prime at that cardinality is 1409. Optimality is conditional on keeping the test at 3. For each unsafe placement, factor each translated position and form the set of prime divisors that can reject it. Branch on a shortest unhit set, trying each of its primes. This enumerates every minimal panel, because each panel must include one of those primes. De-duplicate sorted panels. The certificate concerns the entire **two-edit** family on the fixed prime prefix only; no extension to arbitrary combinations or to an unbounded prime sequence is asserted.

```js
function pair(N,d,maxK){
 const sie=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),ps=[];
 for(let p=2;p<sie.length&&ps.length<N+2;p++)if(!sie[p]){ps.push(p);for(let k=p*p;k<sie.length;k+=p)sie[k]=1;}
 const R=[Uint8Array.from({length:N},(_,i)=>(ps[i+2]-ps[i+1])/2)];
 for(let t=1;t<=d;t++){const old=R[t-1],row=Uint8Array.from({length:old.length-1},(_,i)=>Math.abs(old[i+1]-old[i]));R.push(row);}

 const V=new Uint8Array(d+maxK+4),W=new Uint8Array(d+maxK+4);
 let far=0,anyShift=0,win=null,dist={};let changed=[];let eligible=0,live=0,bad=0,result=null,first=null,records=[];
 const delta=g=>g<=2?0:((Math.floor((g-3)/2)&1)?-2:2);
 for(let j=0;j<N;j++){
  const delta0=delta(R[0][j]);if(!delta0)continue;
  let legal=true;
  for(let s=1;s<=maxK&&j+s<N;s++){
   {const x=ps[j+s+1]+2*delta0;if([3].some(p=>x%p===0&&x!==p))legal=false;}
   if(!legal)break;anyShift=Math.max(anyShift,s);
   if(delta(R[0][j+s])!==-delta0)continue;
   eligible++;dist[s]=(dist[s]??0)+1;if(s>far){far=s;win=[j,s];}let from=j,to=j+s,gone=false;
   V.set(R[0].subarray(from,to+1),0);V[0]+=delta0;V[s]-=delta0;
   for(let t=0;t<d;t++){
    const l=Math.max(0,from-1),r=Math.min(to,N-t-2),A=R[t],B=R[t+1];let f=r+1,h=l-1;
    for(let k=l;k<=r;k++){const x=k===from-1?A[k]:V[k-from],y=k===to?A[k+1]:V[k+1-from],v=Math.abs(x-y);W[k-l]=v;if(v!==B[k]){if(f===r+1)f=k;h=k;}}
    if(h<f){gone=true;break;}
    V.set(W.subarray(f-l,h-l+1),0);from=f;to=h;
   }
   if(gone)continue;live++;
   const report=(i)=>({j,s,delta0,i,old:R[d][i],value:V[i-from],gaps:[...R[0].subarray(j,j+s+1)],p:ps.slice(j+1,j+s+3),cone:ps.slice(i+1,i+d+3)});
   changed.push(report(from));for(let i=from;i<=to;i++)if(V[i-from]!==R[d][i]){first??=report(i);if(V[i-from]>((i&1)?1:2)){result??=report(i);records.push(report(i));bad++;break;}}
  }
 }
 return {N,d,eligible,live,bad,first,result,records,far,anyShift,win,dist,changed};
}

const a=pair(262144,110,512);
if(a.eligible!==91576||a.anyShift!==12||a.live!==17||a.bad!==10)throw Error("census");
// The first rejected shifted position cuts off all later candidates for that start.
// The checked radius 512 is immaterial since no start reaches even 13.
function factors(n){let s=[];for(let p=2;p*p<=n;p++)if(n%p===0){s.push(p);while(n%p===0)n/=p;}if(n>1)s.push(n);return s;}
function optimize(rows){
 const sets=rows.map(r=>[...new Set(r.p.slice(1,-1).flatMap(v=>factors(v+2*r.delta0)))]);
 let best=Infinity,W=new Set;
 function dfs(ch,rem){
  if(!rem.length){if(ch.length<best){best=ch.length;W.clear()}if(ch.length===best)W.add(ch.sort((a,b)=>a-b).join(","));return;}
  if(ch.length>=best)return;
  rem=rem.slice().sort((a,b)=>a.length-b.length);
  for(const p of rem[0])dfs([...ch,p],rem.filter(r=>!r.includes(p)));
 }
 dfs([],sets);
 const cap=Math.min(...[...W].map(x=>Math.max(...x.split(",").map(Number))));
 return [best,W.size,cap];
}
if(optimize(a.records).join()!=="7,384,1409"||optimize(a.changed).join()!=="8,64,1409")throw Error("panels");
// For the wheel-through-47 result replace the [3] test in pair() by
// [3,5,7,11,13,17,19,23,29,31,37,41,43,47] and rerun.
```
