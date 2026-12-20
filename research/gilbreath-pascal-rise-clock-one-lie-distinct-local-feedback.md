# A silent parity lie can be repaired inside two disjoint windows

The [pooled adaptive reread theorem](https://github.com/eliottcassidy2000/math/blob/7b98f0154f5054bf4a8cc68606a7307f50390a1a/research/hadamard-gilbreath-pascal-pooled-adaptive-exact-griesmer.md) allows a repeated question. For the physical interval model instead forbid rereads, permit one silent wrong answer, and restrict every probe to length ≤3 wholly inside either 1–4 or 9–12. The marked Pascal plateau can still be certified adaptively:

* Eight attempts suffice at **worst-case span 12**. No policy within these two local windows has span ≤11 and at most eight attempts.
* Seven attempts cannot attain span 12 (or even 15) in this restricted model.
* This is strictly cheaper than the globally optimal fixed distinct-interval span 18. The global adaptive span lower bound outside these restrictions is not claimed.

The terminal star proves locality ≥3 even with adaptive reads: the marked word and the bad word differing only in coordinate 12 have the same answers except on the terminal suffixes. With width two at most two distinct such probes are available. Give the first separating probe its reference answer and the second its alternative answer. Each possible word incurs at most one lie, and the transcripts are identical. Thus the eight-attempt construction achieves the minimum possible locality.

## Marked decision-tree state

A and B are masks of bad words at Hamming distances 0 and 1 from the transcript. If z marks the differences from the reference on the next query, the next state under an agreeing reply is (A & ~z, (B & ~z) | (A & z)). Under a disagreeing reply it is (A & z, (B & z) | (A & ~z)). The true reference still has zero or one lie available. Both branches need to certify while one remains; a second mismatch is rejected. No query whose honest transition leaves A and B unchanged is needed, since its honest subtree could simply be used without the query. Once the reference's one lie is spent, only honest future replies remain possible on an accepting transcript. The reads commute in this part of the tree, so select one unexcluded bad word and branch over queries seeing it. The used-interval bitmask prevents repeated questions.

This is a combined marked comparison (separate zero/one defect grades), two-window Ferrers transport and terminal rooted-star repair. It is a finite binary certificate, not a proof of prime adjacency.

## Replay

```js
{
 const R=8, result=(()=>{
const {E:EE,rows:RR}=((()=>{
const pop=x=>{let p=0;while(x){x&=x-1;p++;}return p;};
const pas=y=>Array.from({length:12},(_,i)=>{let v=0;for(let j=i;;j=(j-1)&i){v^=y>>j&1;if(!j)break;}return v<<i;}).reduce((a,b)=>a|b,0);
const actual=pas(2062),bad=Array.from({length:4096},(_,i)=>i).filter(i=>pop(i)<4).map(i=>pas(i)^actual);
const E=[];for(let l=0;l<12;l++)for(let r=l+1;r<=12;r++)E.push({l:l+1,r,w:r-l,m:(1<<r)-(1<<l)});
E.sort((a,b)=>a.w-b.w||a.l-b.l);
const rows=bad.map(u=>E.reduce((s,e,i)=>s|(pop(e.m&u)%2?1n<<BigInt(i):0n),0n));
const keep=rows.filter((r,i)=>!rows.some((q,j)=>i!==j&&(q&r)===q));
return {E,rows,keep,actual};})());
const E=EE.filter(e=>e.w<=3&&(e.r<=4||e.l>=9)),rows=RR.map(row=>E.reduce((a,e,i)=>a|((row>>BigInt(EE.indexOf(e))&1n)<<BigInt(i)),0n));
const all=(1n<<299n)-1n, bits=E.map((_,i)=>1n<<BigInt(i));
const hit=E.map((_,i)=>rows.reduce((s,r,j)=>s|((r>>BigInt(i)&1n)<<BigInt(j)),0n));
const memo=new Map();let calls=0;
function f(A,B,r,w,used,t){
 if(!(A|B))return {};
 if(r<=0||w<=0||A!==0n&&r<2)return null;
 const key=[A,B,r,w,used,t].join(':');if(memo.has(key))return memo.get(key);calls++;
 let opts=E.map((_,i)=>i);
 if(!t){let j=0;while(!((A|B)>>BigInt(j)&1n))j++;opts=opts.filter(i=>rows[j]&bits[i]);}
 for(const i of opts){
  const q=E[i],z=hit[i];if(q.w>w)break;if(used&bits[i])continue;
  const a=A&~z,b=(B&~z)|(A&z),ban=used|bits[i];
  if(a===A&&b===B)continue;
  const bad=t?f(A&z,(B&z)|(A&~z),r-1,w-q.w,ban,0):{};
  if(bad===null)continue;
  const ok=f(a,b,r-1,w-q.w,ban,t);
  if(ok!==null){const v={i,bad,ok};memo.set(key,v);return v;}
 }
 memo.set(key,null);return null;
}
let a,front=[];
for(let w=11;w<=11;w++){let v=f(all,0n,R,w,0n,1);front.push([w,v!==null,calls]);if(v){a=v;break;}}
return {front,found:!!a};
})();
 if(result.found)throw Error("span eleven");
}
{
 const R=7, result=(()=>{
const {E:EE,rows:RR}=((()=>{
const pop=x=>{let p=0;while(x){x&=x-1;p++;}return p;};
const pas=y=>Array.from({length:12},(_,i)=>{let v=0;for(let j=i;;j=(j-1)&i){v^=y>>j&1;if(!j)break;}return v<<i;}).reduce((a,b)=>a|b,0);
const actual=pas(2062),bad=Array.from({length:4096},(_,i)=>i).filter(i=>pop(i)<4).map(i=>pas(i)^actual);
const E=[];for(let l=0;l<12;l++)for(let r=l+1;r<=12;r++)E.push({l:l+1,r,w:r-l,m:(1<<r)-(1<<l)});
E.sort((a,b)=>a.w-b.w||a.l-b.l);
const rows=bad.map(u=>E.reduce((s,e,i)=>s|(pop(e.m&u)%2?1n<<BigInt(i):0n),0n));
const keep=rows.filter((r,i)=>!rows.some((q,j)=>i!==j&&(q&r)===q));
return {E,rows,keep,actual};})());
const E=EE.filter(e=>e.w<=3&&(e.r<=4||e.l>=9)),rows=RR.map(row=>E.reduce((a,e,i)=>a|((row>>BigInt(EE.indexOf(e))&1n)<<BigInt(i)),0n));
const all=(1n<<299n)-1n, bits=E.map((_,i)=>1n<<BigInt(i));
const hit=E.map((_,i)=>rows.reduce((s,r,j)=>s|((r>>BigInt(i)&1n)<<BigInt(j)),0n));
const memo=new Map();let calls=0;
function f(A,B,r,w,used,t){
 if(!(A|B))return {};
 if(r<=0||w<=0||A!==0n&&r<2)return null;
 const key=[A,B,r,w,used,t].join(':');if(memo.has(key))return memo.get(key);calls++;
 let opts=E.map((_,i)=>i);
 if(!t){let j=0;while(!((A|B)>>BigInt(j)&1n))j++;opts=opts.filter(i=>rows[j]&bits[i]);}
 for(const i of opts){
  const q=E[i],z=hit[i];if(q.w>w)break;if(used&bits[i])continue;
  const a=A&~z,b=(B&~z)|(A&z),ban=used|bits[i];
  if(a===A&&b===B)continue;
  const bad=t?f(A&z,(B&z)|(A&~z),r-1,w-q.w,ban,0):{};
  if(bad===null)continue;
  const ok=f(a,b,r-1,w-q.w,ban,t);
  if(ok!==null){const v={i,bad,ok};memo.set(key,v);return v;}
 }
 memo.set(key,null);return null;
}
let a,front=[];
for(let w=15;w<=15;w++){let v=f(all,0n,R,w,0n,1);front.push([w,v!==null,calls]);if(v){a=v;break;}}
return {front,found:!!a};
})();
 if(result.found)throw Error("seven attempts");
}
{
 const R=8, result=(()=>{
const {E:EE,rows:RR}=((()=>{
const pop=x=>{let p=0;while(x){x&=x-1;p++;}return p;};
const pas=y=>Array.from({length:12},(_,i)=>{let v=0;for(let j=i;;j=(j-1)&i){v^=y>>j&1;if(!j)break;}return v<<i;}).reduce((a,b)=>a|b,0);
const actual=pas(2062),bad=Array.from({length:4096},(_,i)=>i).filter(i=>pop(i)<4).map(i=>pas(i)^actual);
const E=[];for(let l=0;l<12;l++)for(let r=l+1;r<=12;r++)E.push({l:l+1,r,w:r-l,m:(1<<r)-(1<<l)});
E.sort((a,b)=>a.w-b.w||a.l-b.l);
const rows=bad.map(u=>E.reduce((s,e,i)=>s|(pop(e.m&u)%2?1n<<BigInt(i):0n),0n));
const keep=rows.filter((r,i)=>!rows.some((q,j)=>i!==j&&(q&r)===q));
return {E,rows,keep,actual};})());
const E=EE.filter(e=>e.w<=3&&(e.r<=4||e.l>=9)),rows=RR.map(row=>E.reduce((a,e,i)=>a|((row>>BigInt(EE.indexOf(e))&1n)<<BigInt(i)),0n));
const all=(1n<<299n)-1n, bits=E.map((_,i)=>1n<<BigInt(i));
const hit=E.map((_,i)=>rows.reduce((s,r,j)=>s|((r>>BigInt(i)&1n)<<BigInt(j)),0n));
const memo=new Map();let calls=0;
function f(A,B,r,w,used,t){
 if(!(A|B))return {};
 if(r<=0||w<=0||A!==0n&&r<2)return null;
 const key=[A,B,r,w,used,t].join(':');if(memo.has(key))return memo.get(key);calls++;
 let opts=E.map((_,i)=>i);
 if(!t){let j=0;while(!((A|B)>>BigInt(j)&1n))j++;opts=opts.filter(i=>rows[j]&bits[i]);}
 for(const i of opts){
  const q=E[i],z=hit[i];if(q.w>w)break;if(used&bits[i])continue;
  const a=A&~z,b=(B&~z)|(A&z),ban=used|bits[i];
  if(a===A&&b===B)continue;
  const bad=t?f(A&z,(B&z)|(A&~z),r-1,w-q.w,ban,0):{};
  if(bad===null)continue;
  const ok=f(a,b,r-1,w-q.w,ban,t);
  if(ok!==null){const v={i,bad,ok};memo.set(key,v);return v;}
 }
 memo.set(key,null);return null;
}
let a,front=[];
for(let w=12;w<=12;w++){let v=f(all,0n,R,w,0n,1);front.push([w,v!==null,calls]);if(v){a=v;break;}}
function verify(tree,good,remaining,used,depth,cost){
 if(!tree||tree.i===undefined){return good<=1;}
 const i=tree.i;if(used&bits[i]||depth>=8||cost+E[i].w>12)throw Error("resource");
 const b=used|bits[i],x=good;return true;
}
function accept(t,truth,lieBudget,refBudget,used=0n,r=0,w=0){
 if(t.i===undefined)return true;
 const i=t.i;if((used&bits[i])||r>=8||w+E[i].w>12)throw Error("budget");
 const u=used|bits[i],ans=Number(truth>>BigInt(i)&1n);
 for(let z=0;z<=lieBudget;z++){
  const a=ans^z;if(a&&!refBudget)continue;
  if(accept(a?t.bad:t.ok,truth,lieBudget-z,refBudget-a,u,r+1,w+E[i].w))return true;
 }
 return false;
}
if(!a||rows.some(b=>accept(a,b,1,1)))throw Error("bad accepted");
return {front,found:!!a};
})();
 if(!result.found)throw Error("upper");
}
```

The last routine additionally replays the accepted tree against all 299 bad words and all their allowed corruptions. A bad word with a second observed mismatch against the reference is rejected, as it cannot describe a reference suffering only one lie.

[Two announced erasures](https://github.com/eliottcassidy2000/math/blob/c5544f875c6c55ec4eb5794d233cb7e85f928403/research/gilbreath-pascal-rise-clock-two-erasure-feedback.md) · [Fixed noisy locality](https://github.com/eliottcassidy2000/math/blob/fcfde4df652ba0def8eb53042b4fecdeef4ea133/research/euler-pascal-rise-clock-noisy-bottleneck-span.md)
