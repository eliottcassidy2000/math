# The seven-prime tent scale bound survives one missed label at every prime width

The [seven-prime hitting-set theorem](https://github.com/eliottcassidy2000/math/blob/a942883b9e34b92b94b20027488e25b7f2bbe404/research/ramanujan_gilbreath_large_sharp_tents_seven_prime_hitting_set.md) uses each common wheel 15ab to forbid an otherwise perfect signed tent. What if one physical label is allowed to fail the entire wheel? **At every prime tent parameter q≥257, the same six of seven bound still holds.** For composite q≥252 the local pair constraints can weaken only at q=265 and 285, and only for the pair (23,29).

As before let the scale s be coprime to 15, and require all labels to exceed 29. Permit one unrestricted label, while every other label must be prime. Whenever a,b are both coprime to s, all but at most one physical label must be units modulo 15ab. Equivalently, after scaling by s^−1, the same unit restriction applies to a normalized tent. The calculation below forbids even that weakened word at every prime q≥257, for all 21 pairs a,b in {7,11,13,17,19,23,29}. Hence those primes not dividing s form an independent set in the complete graph, of size at most one. This yields s≥7,436,429 as in the original result. Even a single skipped or composite marked label cannot evade it. It does not test the s divisible by 3 or 5 branch, or prove that any prime packet exists.

At 265 or 285 the pair (23,29) alone admits one missed label on its own wheel. The other twenty pair tests still require at least five primes to divide the scale; they do not establish simultaneous attainability. For q≥286 all 21 pair constraints are restored at arbitrary integer q.

## Defect-aware seam

Work with final normalized half-gap v and label t just after that gap. The ascending half starts with two identical gaps v, hence its first three labels are t−4v,t−2v,t. Track two exact-cost frontiers F and G for zero and one nonunit label. Each signed height move advances t by 2v at the new height; appending a unit preserves cost, appending a nonunit takes F into G and removes paths already in G. This counts **labels**, not failing prime factors.

The two half paths overlap in the central gap and in its two endpoint labels. Reflect the backward half by negating its labels. The seam relates its terminal t' to the forward terminal t by t'=2v−t. The signed normalized frontier is invariant under (v,t)↦(−v,−t), so the backward bits can be looked up after shifting the row at −v by 2v. If both shared labels are units, F/F is clean and F/G or G/F has one missed label. If exactly one shared label is nonunit, the G/G seam has one missed label, counted twice before gluing. Both shared labels nonunit is impossible at this budget. There is no other overcount: the halves share no other labels.

The two frontiers are updated for every width until both empty, after which no later match is possible. For (23,29), the last clean match is 251, the only one-defect matches above 251 are 265 and 285 (both use the off-seam case), and both rising frontiers empty at 428. Every other pair has last at most 220 even with one missed label. A separate literal sign-word enumeration at four small wheels checks all three seam cases. A wheel witness concerns admissibility only, not marked primality.

```js
function oneDefect(ps,B){
 const P=ps.reduce((a,b)=>a*b,1),one=1n,mask=(one<<BigInt(P))-one;
 let U=0n;for(let t=P-1;t>=0;t--)U=(U<<one)|BigInt(+ps.every(p=>t%p));
 const V=mask^U,neg=Array.from({length:P},(_,v)=>(P-v)%P),sh=neg.map((_,v)=>BigInt(2*v%P)),rest=sh.map(x=>BigInt(P)-x);
 const R=(x,v)=>((x<<sh[v])|(x>>rest[v]))&mask;
 const s0=neg.map((_,v)=>U&R(U,v)),s1=neg.map((_,v)=>U^R(U,v));
 let F=s0.map((g,v)=>g&R(R(U,v),v));
 let G=s0.map((g,v)=>{const a=R(U,v),b=R(a,v);return (V&a&b)|(U&(mask^a)&b)|(U&a&(mask^b));});
 let f=Array(P),g=Array(P),last0=0,last1=0,gone=0,examples=[],extensions=[];
 for(let h0=1;h0<=B;h0++){
  const h=h0%P;let alive=false;
  for(let v=0;v<P;v++){
   let a=v+h,b=v-h;if(a>=P)a-=P;if(b<0)b+=P;
   const z=R(F[a]|F[b],v);
   f[v]=z&U;g[v]=(R(G[a]|G[b],v)&U)|(z&V);
   if(f[v]||g[v])alive=true;
  }
  let ways=[false,false,false];for(let v=0;v<P;v++){
   const b=R(f[neg[v]],v),c=R(g[neg[v]],v);
   if(f[v]&b)ways[0]=true;
   if(((f[v]&c)|(g[v]&b))&s0[v])ways[1]=true;
   if(g[v]&c&s1[v])ways[2]=true;
   if(ways.every(Boolean))break;
  }
  if(ways[0])last0=h0;
  if(ways.some(Boolean)){last1=h0;if(!ways[0])extensions.push([h0,ways[1]?1:0,ways[2]?1:0]);}
  examples.push([h0,ways]);
  if(!alive){gone=h0;break;}
  [F,f]=[f,F];[G,g]=[g,G];
 }
 return {P,last0,last1,gone,examples,extensions};
}


function brute(ps,q){
 const P=ps.reduce((x,y)=>x*y,1),steps=[0,...Array.from({length:q},(_,i)=>i+1),...Array.from({length:q},(_,i)=>q-i),0];
 const U=t=>ps.every(p=>t%p!==0),out=[false,false,false];
 for(let v=0;v<P;v++)for(let a=0;a<P;a++)for(let w=0;w<2**(2*q);w++){
  let cur=v,l=a,b=[],i=0,index=0;if(!U(l))b.push(index);
  l=(l+2*cur)%P;index++;if(!U(l))b.push(index);
  for(const d of steps){
   if(d)cur=(cur+P+((w>>i++&1)?d:-d))%P;
   l=(l+2*cur)%P;index++;if(!U(l)){b.push(index);if(b.length>1)break;}
  }
  if(!b.length)out[0]=true;
  if(b.length===1)out[b[0]===q+1||b[0]===q+2?2:1]=true;
 }
 return out;
}

for(const ps of [[3],[5],[3,5],[5,7]]){
 const a=oneDefect(ps,5).examples;
 if(JSON.stringify(a)!==JSON.stringify(a.map(([q])=>[q,brute(ps,q)])))throw Error("seam");
}
for(const [a,b,last0,last1,gone] of [[7,11,25,35,55],[7,13,31,35,61],[7,17,31,35,61],[7,19,31,35,61],[7,23,31,35,61],[7,29,31,35,61],[11,13,43,50,97],[11,17,43,51,128],[11,19,50,51,97],[11,23,50,51,129],[11,29,50,51,133],[13,17,60,75,128],[13,19,70,82,175],[13,23,100,100,186],[13,29,109,134,186],[17,19,130,130,202],[17,23,123,126,213],[17,29,130,168,345],[19,23,154,184,288],[19,29,220,220,417],[23,29,251,285,428]]){
 const z=oneDefect([3,5,a,b],gone);
 if(z.last0!==last0||z.last1!==last1||z.gone!==gone)throw Error(JSON.stringify([a,b,z]));
 if(a===23&&b===29&&JSON.stringify(z.extensions.filter(t=>t[0]>=252))!=="[[265,1,0],[285,1,0]]")
  throw Error("late extensions");
}
```
