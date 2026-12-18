# The width-35 product collision has three parity clocks, not one

[Neményi computed the 32-phase clock of the actual prime pair](https://github.com/eliottcassidy2000/abstract-structures/blob/ccc255398a295d1f72217879aaced095ded468d1/abstract-concepts/gilbreath-parity-product-collision-universal-append-clock.md). For the same two mandatory rows `4i+2,4i+4`, three raw parity bits at each end, and equal old apex parity, the exhaustive width-35 binary census gives exactly **three signed trades up to global sign**:

| Positive sites | Negative sites | Nonzero phases out of 32 | First hit |
|---|---|---:|---:|
| 7,17,25 | 8,12,31 | 13 | 5 |
| 3,13,19 | 4,6,31 | 9 | 1 |
| 3,8,12,13,19 | 4,6,7,17,25 | 16 | 1 |

The last row is the verified actual-prime parity trade; the first two here are binary trades, not statements about consecutive primes. Thus the particular actual pair separates on the first append, but a universal forward horizon over this whole binary fiber **needs five appends**. Reading only phases 1 and 5 already distinguishes all candidates.

## Exact code and budgets

For old length n, an XOR support D gives the future apex parity difference at phase t by the Lucas XOR over `i in D` with `i` a submask of `n−1+t`. The appended common parities cancel. The two first supports above span the three difference clocks. The nonzero column types have multiplicities 10,6,3; the other 13 phases give no separation. Concretely their lists are
```
10: 6,7,8,13,15,17,22,23,24,25
 6: 1,2,3,10,18,26
 3: 5,9,19
```
One fiber actually has three masks: start from support `{4,6,8,12,31}` and apply either of the first two signed trades. No fiber has four: then the two trades would each act from one base, and also their XOR would have to preserve both log-valuations. Since their supports overlap only at 31, the XOR would remove twice the nonzero signed valuation column there, an impossibility.

For a fixed reading bank using distinct phase residues, let a,b,c count the three informative types. Pair distances are a+b, a+c, b+c, with caps a≤10,b≤6,c≤3. For required distance d≤9 the minimum total is exactly `max(ceil(3d/2),2d−3)`. The first bound sums the three distances; the second uses a,b≥d−c. Attainment uses balanced counts for d≤6 and (d−3,d−3,3) for d≥7. No bank has distance above nine. The bound remains necessary if the bank is allowed to depend on the initial products, because one product fiber realizes all three differences at once.

With t wrong binary reports, distinct fixed phase budgets at t=0,1,2,3,4 are **2,5,8,11,15**. With feedback and no phase reread they are **2,5,8,11,14**. To verify the latter, the three candidates induce one singleton split per informative type (after known output complement). The exact recursion stores each candidate’s mismatches, the three remaining budgets, and the number of reads left. Try every available type, and require both answers to succeed; stop when at most one candidate is consistent. Two-candidate fibers need no more than 2t+1 separating phases. If t≥5 the pair with nine separating phases cannot be decoded in either model, even adaptively: alternating true answers at informative phases keeps each candidate within five wrong reports. Feedback makes no difference at one error, but saves one probe at four.

The phase menu assumes eventual readout at any chosen residue with matching appended parities. It is not a claim that prime gaps can be selected, that a cap can be read at will, or that all three masks are actual old prime windows. If times must increase, the next representative of an unused phase may be taken one period later. There is no horizon bound for this adaptive test.

## Neighboring widths

The supported signed trade inventory depends on width; the end controls and old apex mark are imposed anew at each width.

| Width | Trades up to sign | Worst first detectable append | Least separating phase density |
|---:|---:|---:|---:|
|32|1|4|32/64|
|33|1|3|32/64|
|34|1|2|32/64|
|35|3|5|18/64|
|36|1|4|26/64|
|37|2|3|26/64|
|38|3|5|24/64|
|39|9|4|18/64|
|40|4|3|24/64|
|41|4|3|18/64|

The enumeration drops a site whenever only it contains a named prime in either product row (including its multiplicity). When a valuation row has exactly two remaining sites with equal valuation it forces opposite ternary signs, which can be grouped by connected components. The remaining grouped signs are tried exhaustively and checked against **all** valuation equations; zero-phase parity is then checked by Lucas. This gives exact finite bounds, not an actual-prime classification.

## Replay

```js
function run(n,L,R){
const I=Array.from({length:n-L-R},(_,i)=>i+L), ps=[];
for(let k=2;k<=4*n;k++)if(!ps.some(p=>k%p===0))ps.push(k);
const vals=i=>[4*i+2,4*i+4].flatMap(x=>ps.map(p=>{let k=0;while(x%p===0){x/=p;k++;}return k;}));
const V=I.map(vals), A=new Set(I.map((_,i)=>i));
let changed;do{changed=false;for(let j=0;j<2*ps.length;j++){const a=[...A].filter(i=>V[i][j]);if(a.length===1){A.delete(a[0]);changed=true;}}}while(changed);
const J=[...A], adj=J.map(()=>[]);
for(let j=0;j<2*ps.length;j++){
 const a=J.map((x,i)=>V[x][j]?[i,V[x][j]]:null).filter(Boolean);
 if(a.length===2&&a[0][1]===a[1][1]){const [i,k]=a.map(x=>x[0]);adj[i].push(k);adj[k].push(i);}
}
const used=new Set(), G=[];
for(let i=0;i<J.length;i++){
 if(used.has(i))continue;
 const q=[[i,1]], seen=new Map(q);let odd=false;
 for(let t=0;t<q.length;t++){const [s,h]=q[t];used.add(s);for(const j of adj[s]){
  if(seen.has(j)){if(seen.get(j)===h)odd=true;}else{seen.set(j,-h);q.push([j,-h]);}
 }}
 if(!odd)G.push(q.map(([i,h])=>[I[J[i]],h]));
}
return {I:J.map(i=>I[i]),G};
}

function census(n,L,R){
const {G,I}=run(n,L,R), J=[...new Set(G.flatMap(q=>q.map(x=>x[0])))];
let P=1;while(P<=Math.max(...J))P*=2;
const prime=[];for(let i=2;i<=4*n;i++)if(!prime.some(p=>i%p===0))prime.push(i);
const val=i=>[4*i+2,4*i+4].flatMap(v=>prime.map(p=>{let a=0;while(v%p===0){v/=p;a++;}return a;}));
const g=G.map(q=>{const A=new Int16Array(2*prime.length);for(const [i,s] of q)val(i).forEach((v,j)=>A[j]+=s*v);return A;});
const M=Array.from({length:2*prime.length},(_,i)=>i).filter(i=>g.some(a=>a[i]));
const values=new Int16Array(M.length),gg=g.map(a=>M.map(i=>a[i])),ans=[];
const emit=xs=>{
 const sup=xs.map(x=>x[0]); const on=Array.from({length:P},(_,t)=>t).filter(t=>sup.reduce((a,i)=>a^(((i&~(n-1+t))===0)?1:0),0));
 if(on.includes(0))return;
 let p=1;while(p<P&&!on.every(t=>on.includes((t+p)%P)))p*=2;
 ans.push({w:sup.length,p,k:on.filter(i=>i<p).length,on:on.filter(i=>i<p),A:xs.filter(x=>x[1]===1).map(x=>x[0]).sort((a,b)=>a-b),B:xs.filter(x=>x[1]===-1).map(x=>x[0]).sort((a,b)=>a-b)});
};
function rec(i,xs){
 if(i===G.length){if(xs.length&&values.every(y=>y===0))emit(xs);return;}
 rec(i+1,xs);
 for(const s of xs.length?[1,-1]:[1]){
  for(let j=0;j<M.length;j++)values[j]+=s*gg[i][j];
  rec(i+1,[...xs,...G[i].map(([x,w])=>[x,w*s])]);
  for(let j=0;j<M.length;j++)values[j]-=s*gg[i][j];
 }
}
rec(0,[]);
return ans;
}
const table=Array.from({length:10},(_,i)=>({n:i+32,a:census(i+32,3,3)}));
if(table.map(r=>r.a.length).join()!=='1,1,1,3,1,2,3,9,4,4')throw Error('trade census');
console.log(table);

function budget(t,N=0){
 const memo=new Map();
 function ok(ls,cs,h){
   const known=ls.map((l,i)=>l<=t?i:-1).filter(i=>i>=0);
   if(known.length<2)return true;
   if(h===0)return false;
   const key=ls.join()+"/"+cs.join()+"/"+h;
   if(memo.has(key))return memo.get(key);
   for(let i=0;i<3;i++)if(cs[i]>0){
      const rr=cs.slice();rr[i]--;
      if([0,1].every(b=>ok(ls.map((l,j)=>Math.min(t+1,l+(b!==+(i===j)))),rr,h-1)))return memo.set(key,true),true;
   }
   memo.set(key,false);return false;
 }
 let n=0;while(n<=19&&!ok([0,0,0],[10,6,3],n))n++;
 return [t,n,memo.size];
}
const adaptive=Array.from({length:5},(_,t)=>budget(t)[1]);
if(adaptive.join()!=='2,5,8,11,14')throw Error(adaptive);
console.log(adaptive);
```
