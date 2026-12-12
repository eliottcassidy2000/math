# Frankl 161: a one-varying path-plus-edge lift needs more than two varying banks if the constant bank is empty

In the stabilized split two-witness \(P_3+K_2\) chart, take one other tight mark \(y\) constant and the other \(z\) varying on \(P_x\). For all remaining ground sizes \(15\le n\le18\), if the \(y\)-basis family has one inactive trace, then the \(z\)-basis family needs **at least three** inactive traces. This is a conditional branch cut; no new overall lower bound follows.

## 1. Shape constraints and budget

Use [the tagged constant-coordinate lift](https://github.com/eliottcassidy2000/math/commit/3e370db856af93c507cc5a577e65201085f3f155) and [the empty-bank path-plus-edge check](https://github.com/eliottcassidy2000/math/commit/d8a5c79f79b40adf809a601a655479b9746a0dc5). The \(y\)-basis family has no witness tags and its lone inactive trace is empty. Every \(y\)-basis active mask has size at least three, and its family is an antichain with empty intersection. The \(z\)-basis family has at most one witness tag per basis, and in a tagged basis the active mask is independent (the forbidden packet subset rule). Inactive trace groups for the double layer are precisely those for \(z\), since the \(y\) trace is empty.

The baseline \(n+25\) allows at most 40 rows across layers \(10,01,11\). The tagged independent-mask minimum for \(01\) is 13 and the old tagged double-layer minimum is six. These are valid here because \(y\) carries no tag, so every adjoined basis union still has at most one witness; the shell charges are unchanged. Thus the \(y\)-layer, in which each active mask comes with three tags and no shell overlap, has at most seven active masks. The replay extracts all 72 permissible \(y\) subfamilies whose active outputs have at most seven masks. An actual, larger \(y\)-basis family only strengthens later constraints.

## 2. One or two varying banks

If \(z\) has one inactive group it too is empty. The prior empty-bank enumeration works with \(y\) restricted to witness-free bases: the minimum over compatible extracted pairs within the necessary singleton cap is 45, already above 40.

If \(z\) has two groups, their inactive sets are disjoint. If one is full, the other is empty. Use the exact shell penalties: one possible shell row in \(01\) from the full bank; up to the eight specified projected shell masks in \(11\) from that bank. The empty bank loses none. An empty-bank basis must have at least three active-and-witness points; physical inclusion from an empty bank to a full one would contradict the antichain, and is forbidden in the test.

If neither group is full, neither loses a shell row in \(01\). At most one group can omit just one inactive coordinate (they are disjoint and there are at least five inactive points). Accordingly allow one bank to erase its full-active \(uv\) mask in layer \(11\), and no other subtraction. This second test relaxes the ranks and any cross-bank comparabilities, so it overincludes.

For both tests also enforce cross-layer absorber compatibility: a physical union of a selected \(y\)-basis with a selected tagged \(z\)-basis enters \(P_x\) if it contains an active edge. All such hits for a given witness must be identical both in their active support and their bank. Hits with the two different witnesses cannot be in the same **proper** bank, since the absorbers unite to the top, including every inactive point. These checks are on the selected subfamilies only, so any actual family must satisfy them.

The replay searches the remaining \(z\)-basis masks by first outstanding omission, requiring each bank to occur as well. It prunes only on monotone occupation, comparability, and the absorber equalities. It reaches 9,000 states in the full/empty case and 3,872 in the two-nonfull relaxation, **neither with a completed pair within budget**. For an actual \(z\)-basis family the recursion can always extract a subfamily supplying an outstanding omission or occupying a missing bank, so stopping at the first complete coverage is sound.

The still-open options for this chart include at least two \(y\) traces, or at least three \(z\) traces if \(y\) has one. This does not solve the both-constant multi-bank cases.

## Exact replay (Node.js)

```js
function single(){
 const E=[3,5,24],L=[3,5,7,24,27,29,31],T=31,U=127,W=96, p=(x)=>{let n=0;for(;x;x&=x-1)n++;return n};
 const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};const bit=x=>1n<<BigInt(x);
 const pt=b=>L.reduce((v,s)=>v|bit(s|b|32)|bit(s|b|64)|bit(s|b|96),0n);
 const opts=Array.from({length:128},(_,x)=>x).filter(x=>p(x)>=3&&(x&W)!==W&&(!(x&W)||!E.some(e=>(x&e)===e)));
 const under=(x,y)=>(x&y)===x, G=new Map;
 function rec(om,v,as){
  if(pop(v)>22)return;
  const id=as.reduce((s,x)=>s|bit(x),0n);if(G.has(id))return;
  if(om===U){G.set(id,{as,v,c:pop(v)});return;}
  const b=(U^om)&-(U^om);
  for(const x of opts)if(!(x&b)&&!as.some(y=>under(x,y)||under(y,x)))rec(om|(U^x),v|pt(x),[...as,x]);
 }
 rec(0,0n,[]);
 const all=[...G.values()], valid={}, pre={};let best=80,min=null,audits=0,bad=0, tight=[];
 for(let i=0;i<all.length;i++)for(let j=0;j<all.length;j++){
  const A=all[i],B=all[j],base=A.c+B.c;if(A.as.some(x=>x&W)||base>35)continue;
  let a=0,b=0,d=0n,ok=true;audits++;
  outer:for(const x of A.as)for(const y of B.as){
   const u=x|y;d|=pt(u);
   if(!(u&W)||!E.some(e=>(u&e)===e))continue;
   if((u&W)===W){ok=false;break outer;}
   if((u&W)===32){if(a&&a!==u){ok=false;break outer;}a=u;}else{if(b&&b!==u){ok=false;break outer;}b=u;}
   if(a&&b){ok=false;break outer;}
  }
  const val=base+pop(d);pre[val]=(pre[val]||0)+1;
  if(!ok){bad++;continue;}valid[val]=(valid[val]||0)+1;
  if(val<=40)tight.push({A:A.as,B:B.as,val});if(val<best){best=val;min={A:A.as,B:B.as,base,d:pop(d),a,b};}
 }
 return {charts:all.length,audits,bad,best,min,tight};
}
function full(edges){
 const T=31,U=127,Ls=new Set([0]),bc=x=>{let n=0;for(;x;x&=x-1)n++;return n},pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n},bit=x=>1n<<BigInt(x);
 for(const e of edges)for(const s of [...Ls])Ls.add(e|s);Ls.delete(0);const L=[...Ls];
 const lt=(a,b)=>(a&b)===a;
 const shape=b=>L.reduce((c,s)=>c|bit(s|b|32)|bit(s|b|64)|bit(s|b|96),0n);
 const shell=[63,95,127,126,125,123,119,111].reduce((c,x)=>c|bit(x),0n);
 let Ys=new Map();
 function enumY(cover,out,ys){
  if(pc(out)>7)return;
  if(cover===T){Ys.set(ys.reduce((s,y)=>s|bit(y),0n),ys);return}
  const pick=(T^cover)&-(T^cover);
  for(let a=0;a<=T;a++)if(!(a&pick)&&bc(a)>=3&&!ys.some(y=>lt(a,y)||lt(y,a)))
    enumY(cover|(T^a),L.reduce((c,x)=>c|bit(x|a),out),[...ys,a]);
 }
 enumY(0,0n,[]);
 let count=0,min=100,sol=[];
 for(const ys of Ys.values()){
  const A=[[],[]];
  for(let z=0;z<=U;z++){
   if((z&96)===96||((z&96)&&edges.some(e=>(z&e)===e)))continue;
   const hits=(z&96)?[...new Set(ys.map(y=>y|z).filter(a=>edges.some(e=>(a&e)===e)))]:[];
   if(hits.length>1)continue;
   const raw=shape(z), both=ys.reduce((c,y)=>c|shape(z|y),0n);
   if(bc(z)>=3)A[0].push([z,raw,both,hits[0]??0]);
   A[1].push([z,raw&~bit(127),both&~shell,hits[0]??0]);
  }
  const visited=new Set();
  function go(m,zs,a,b,c,d){
   const cost=3*pc(ys.reduce((v,y)=>L.reduce((w,x)=>w|bit(x|y),v),0n))+pc(a)+pc(b)+pc(c)+pc(d);
   if(cost>40)return;
   const g=(zs.some(z=>z[0]===0)?1:0)|(zs.some(z=>z[0]===1)?2:0);
   const id=zs.map(([i,z])=>128*i+z).sort((a,b)=>a-b).join();
   if(visited.has(id))return;visited.add(id);count++;
   if(m===U&&g===3){min=Math.min(min,cost);sol.push({ys,zs,cost});return}
   const q=(U^m)&-(U^m);
   for(let i=0;i<2;i++)for(const [z,r,s,h] of A[i]){
    if((!q||z&q)&&(g&(1<<i)))continue; if(h&&zs.some(([j,u,k])=>k&&((h&96)===(k&96)?i!==j||h!==k:!i&&!j)))continue;
    if(zs.some(([j,t])=>i===j?(lt(z,t)||lt(t,z)):i===0?lt(z,t):lt(t,z)))continue;
    go(m|(U^z),[...zs,[i,z,h]],i?a:a|r,i?b|r:b,i?c:c|s,i?d|s:d);
   }
  }
  go(0,[],0n,0n,0n,0n);
 }
 return {ys:Ys.size,count,min,sol};
}
function nonfull(edges){
 const T=31,U=127,Ls=new Set([0]),bc=x=>{let n=0;for(;x;x&=x-1)n++;return n},pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n},bit=x=>1n<<BigInt(x);
 for(const e of edges)for(const s of [...Ls])Ls.add(e|s);Ls.delete(0);const L=[...Ls];
 const lt=(a,b)=>(a&b)===a;
 const shape=b=>L.reduce((c,s)=>c|bit(s|b|32)|bit(s|b|64)|bit(s|b|96),0n);
 const shell=[63,95,127,126,125,123,119,111].reduce((c,x)=>c|bit(x),0n);
 let Ys=new Map();
 function enumY(cover,out,ys){
  if(pc(out)>7)return;
  if(cover===T){Ys.set(ys.reduce((s,y)=>s|bit(y),0n),ys);return}
  const pick=(T^cover)&-(T^cover);
  for(let a=0;a<=T;a++)if(!(a&pick)&&bc(a)>=3&&!ys.some(y=>lt(a,y)||lt(y,a)))
    enumY(cover|(T^a),L.reduce((c,x)=>c|bit(x|a),out),[...ys,a]);
 }
 enumY(0,0n,[]);
 let count=0,min=100,sol=[];
 for(const ys of Ys.values()){
  const A=[[],[]];
  for(let z=0;z<=U;z++){
   if((z&96)===96||((z&96)&&edges.some(e=>(z&e)===e)))continue;
   const hits=(z&96)?[...new Set(ys.map(y=>y|z).filter(a=>edges.some(e=>(a&e)===e)))]:[];
   if(hits.length>1)continue;
   const raw=shape(z), both=ys.reduce((c,y)=>c|shape(z|y),0n);
   A[0].push([z,raw,both,hits[0]??0]);
   A[1].push([z,raw,both&~bit(127),hits[0]??0]);
  }
  const visited=new Set();
  function go(m,zs,a,b,c,d){
   const cost=3*pc(ys.reduce((v,y)=>L.reduce((w,x)=>w|bit(x|y),v),0n))+pc(a)+pc(b)+pc(c)+pc(d);
   if(cost>40)return;
   const g=(zs.some(z=>z[0]===0)?1:0)|(zs.some(z=>z[0]===1)?2:0);
   const id=zs.map(([i,z])=>128*i+z).sort((a,b)=>a-b).join();
   if(visited.has(id))return;visited.add(id);count++;
   if(m===U&&g===3){min=Math.min(min,cost);sol.push({ys,zs,cost});return}
   const q=(U^m)&-(U^m);
   for(let i=0;i<2;i++)for(const [z,r,s,h] of A[i]){
    if((!q||z&q)&&(g&(1<<i)))continue; if(h&&zs.some(([j,u,k])=>k&&((h&96)===(k&96)?i!==j||h!==k:i===j)))continue;
    if(zs.some(([j,t])=>i===j&&(lt(z,t)||lt(t,z))))continue;
    go(m|(U^z),[...zs,[i,z,h]],i?a:a|r,i?b|r:b,i?c:c|s,i?d|s:d);
   }
  }
  go(0,[],0n,0n,0n,0n);
 }
 return {ys:Ys.size,count,min,sol};
}
const s=single(),a=full([3,5,24]),b=nonfull([3,5,24]);
if(s.best!==45||a.sol.length||b.sol.length||a.ys!==72||b.ys!==72||a.count!==9000||b.count!==3872)throw Error("census");
console.log({one:s.best,full:a.count,nonfull:b.count});
```
