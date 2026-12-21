# Both span-18 quaternary windows are forced at the optimum

**FINITE-EXACT.** In [Euler’s wheel-1155 primitive packing](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md), fix the same start, end, observation order, positive gap cap and span 625. Distinguish skeletons by their seeded marked state and their ordered sequence of ordinary or primitive transition instances. This is a count of skeletons, not a count of raw tapes or coefficient words.

| Primitive cutoff | Maximum factor | Number of maximizing skeletons | Forced span/factor triples |
| --- | ---: | ---: | ---: |
| 12 | 32,768 | 650,099,726,717,256,990,720,000 | 10 |
| 15 | 1,990,656 | 74,357,811,879,424,819,200 | 12 |
| 18 | 84,934,656 | 5,599,772,559,360,000 | 12 |

At cutoff 18 both windows **277–295 and 382–400** of factor four occur in *every* maximizing skeleton. There is no other quaternary window on any optimum. The other ten forced windows are 112–130, 172–187, 187–205, 235–250, 340–355, 403–415, 427–445, 445–460, 592–610, and 613–625. At cutoff 15 the 382–397 ternary window is forced; at 18 the longer quaternary piece replaces that same starting span.

## Proof method

On the primitive-state acyclic graph, store at each node the largest incoming product and the number of paths attaining it. Initialize once per seeded marked state. At a product tie add the counts. Reverse the same recurrence to obtain the best continuation and its multiplicity. A marked transition can lie on a maximum iff its incoming optimum, local multiplier, and outgoing optimum multiply to the global maximum. Its occurrence count is then the product of incoming and outgoing multiplicities. Sum over exact state instances sharing the same physical span and factor. They are disjoint events: the strictly increasing span cannot enter the same physical interval twice. A span/factor triple is forced iff this sum equals the total skeleton count. This does not say that one exact marked state must occur there.

This is a finite wheel model, not a count of consecutive-prime tapes. It is a different use of the [marked span fiber](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/gilbreath-span-fiber-adaptive-gap-reads.md): the state is kept through the seam before the counting is projected to the physical interval.

## Replay

Use the prefix of the pinned Euler replay up to (but not including) `function run(K)`, which defines the literal primitive transition list. Append:

```js
function audit(K){
 const D=Array.from({length:626},()=>new Map),R=Array.from({length:626},()=>new Map),G=new Map;
 for(const a of P)if(a.to-a.from<=K){let i=id.get(a.start.join());if(!G.has(i))G.set(i,[]);G.get(i).push(a);}
 const step=(i,fn)=>{for(let a of T[i])for(let j of a)fn(j,S[j][1],1,null);
 for(let a of G.get(i)||[])fn(id.get(a.end.join()),a.to-a.from,a.paths.length,a);};
 function init(p,E,s,k){if(k===4){D[s].set(id.get([p,...E].join()),[1n,1n]);return;}
  for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!(q%3&&q%5&&q%7&&q%11))continue;let A=[g],x=g;for(let y of E)A.push(x=Math.abs(x-y));init(q,A,s+g,k+1);}
 }init(527,[],0,0);
 function put(Q,j,v,n){let o=Q.get(j);if(!o||v>o[0])Q.set(j,[v,n]);else if(v===o[0])o[1]+=n;}
 for(let s=0;s<625;s++)for(let [i,[v,n]] of D[s])step(i,(j,u,f)=>{if(s+u<=625)put(D[s+u],j,v*BigInt(f),n);});
 let best=0n,num=0n;for(let [i,[v,n]] of D[625]){R[625].set(i,[1n,1n]);if(v>best){best=v;num=n;}else if(v===best)num+=n;}
 let critical=new Map,instances=[];
 for(let s=624;s>=0;s--)for(let [i,[v,n]] of D[s])step(i,(j,u,f,a)=>{
   if(s+u>625)return;
   let q=R[s+u].get(j);if(!q)return;const w=q[0]*BigInt(f);put(R[s],i,w,q[1]);
   if(a&&v*w===best){let label=[a.from,a.to,f].join(":");critical.set(label,(critical.get(label)??0n)+n*q[1]);instances.push([label,String(n*q[1])]);}
 });
 const man=[...critical].filter(([,n])=>n===num).map(x=>x[0]).sort();
 const f4=[...critical].filter(([k])=>k.endsWith(":4")).map(([k,v])=>[k,v.toString()]);
 return {K,best:String(best),num:String(num),man,f4,critical:critical.size,instances:instances.length};
}
const A=[12,15,18].map(audit);
if(A.map(x=>x.num).join()!=="650099726717256990720000,74357811879424819200,5599772559360000"||
   A[2].man.length!==12||A[2].f4.length!==2||A[2].f4.some(([_,n])=>n!==A[2].num))throw Error("forced spans");
console.log(A);
```
