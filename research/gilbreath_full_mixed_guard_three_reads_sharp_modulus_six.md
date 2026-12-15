# Three fixed modular guard reads are exact at ceiling six

The [three-stage modulus-19 guard decoder](https://github.com/eliottcassidy2000/math/blob/927fd36a7e6ebcd78bf98f2213a897e0b1abcc47/research/gilbreath_248_guard_three_stage_full_coverage_mod19.md) holds two selected rows fixed. Instead choose the rows together. **Three fixed linear reads classify all 2,352 tuples using only reply moduli 5 and 6.** The maximum modulus 6 is optimal with three fixed reads, and two fixed reads cannot classify the full domain at that ceiling. This is a full safe/unsafe classification in the projected synthetic envelope, not a single reference certificate.

Use the [proved projected failure predicate](https://github.com/eliottcassidy2000/math/blob/1873f69c5caa051e655df9441b4889a87593c428/research/nemenyi_gilbreath_mod6_guard_combined_coverage_crt_frontier.md):
\[
 z=1\quad\text{or}\quad a=b=1\quad\text{or}\quad(c,d,e)\in\{(5,5,6),(6,5,6)\}.
\]
Here \(a,b,z\) are bits, \(c,e\in\{0,\ldots,6\}\), and \(d\in\{0,\ldots,5\}\). Read
\[
 a+b+3z\bmod6,\qquad c+2d+2e\bmod6,\qquad 3c+d+e\bmod5.
\]
The first reply must be 0 or 1. Among deep tuples the only bad reply pairs for the last two reads are \((3,1)\) and \((4,4)\), each with exactly one preimage. This reaches exactly 876 universally safe tuples while rejecting every other projected tuple. The two deep rows have to change together: neither row alone is an exact deep decoder.

## Why no three fixed reads using only moduli up to five can work

First freeze the outside bits to zero and enumerate the candidate deep rows \( (\mathbb Z/q)^3\), for \(2\le q\le5\), up to multiplying each row by a unit. Retain only triples that separate both bad deep tuples from the 292 good deep tuples. This leaves **204** triples from a menu of 86 nonzero normalized rows. A zero deep row has no effect on separating deep tuples; it cannot appear in an exact bank because the separate two-row check gives no deep decoder below modulus 6. Duplicate normalized deep rows do not help for the same reason.

For any such deep bank let \(S\) be the set of all deep reply words, \(T\) the set of safe deep reply words, and \(F=T-S\). Let \(x,y\) be the response translations for turning on outside bits \(a,b\). The bad outside pattern \(a=b=1,z=0\) fills \(S+x+y\). The three good outside patterns \(000,100,010\) have safe sets \(T,T+x,T+y\). Thus **\(x,y,x+y\) must all lie outside \(F\)**. In 197 of the 204 banks \(F\) is already the full answer group. Of the other seven, six have complement an index-two coset and therefore contain no such additive triple. The remaining bank, in moduli \(3,4,5\), has deep rows \((2,1,1),(1,2,2),(3,1,1)\) and its complement is
\[
 \{(0,2,0),(0,3,1),(1,1,2),(2,0,4),(2,3,3)\}.
\]
That set is also sum-free, including sums with equal inputs. This lower bound does not involve the third outside translation \(z\) at all. For two rows at ceiling 6, the only deep separator up to units and order is the displayed \((5,6)\) pair, and its \(T-S\) fills the entire product, ruling out any full two-read decoder.

This is the fixed-bank minimum at the three-read point. It does not claim the same modulus lower bound for an adaptive tree. It also requires all intervening nuisance contributions to be annihilated, as in the [mod-six frontier](https://github.com/eliottcassidy2000/math/blob/1873f69c5caa051e655df9441b4889a87593c428/research/nemenyi_gilbreath_mod6_guard_combined_coverage_crt_frontier.md). The [marked endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c99df1a512543115f98d61c957557eac5aa013f4/abstract-concepts/fixed-endpoint-collars-and-marked-exception-addresses.md) prompted isolating answer shifts rather than treating the two panels as independent by assumption. The [CRT erasure bank](https://github.com/eliottcassidy2000/math/commit/a0490c2cb58e3fd21c04313d908001f569fc5282) is a separate example where mixed moduli cut genuinely different fibers.

## Replay

~~~js
const W=Array.from({length:294},(_,t)=>[t%7,Math.floor(t/7)%6,Math.floor(t/42)]),bad=[[5,5,6],[6,5,6]];
const rows=q=>Array.from({length:q**3},(_,m)=>[m%q,Math.floor(m/q)%q,Math.floor(m/q/q)]);
const diff=bad.flatMap(v=>W.filter(w=>!bad.some(y=>String(y)===String(w))).map(w=>v.map((x,i)=>x-w[i])));
const uniq=[...new Map(diff.map(x=>[x.join(),x])).values()];
const test=(a,x,q)=>a.reduce((s,v,i)=>s+v*x[i],0)%q===0;
function pool(M){let out=new Map();for(let q=2;q<=M;q++)for(const a of rows(q).slice(1)){let z=0n;uniq.forEach((x,i)=>{if(!test(a,x,q))z|=1n<<BigInt(i);});if(z&&!out.has(z))out.set(z,{a,q,z});}return [...out.values()];}
const all=(1n<<BigInt(uniq.length))-1n;

function banks(M){
 const A=[];const gcd=(a,b)=>b?gcd(b,a%b):a;
 for(let q=2;q<=M;q++)for(const a of rows(q).slice(1)){
  const enc=a=>a[0]+q*a[1]+q*q*a[2];if(Array.from({length:q-1},(_,j)=>j+1).some(u=>gcd(u,q)===1&&enc(a.map(v=>u*v%q))<enc(a)))continue;
  let z=0n;uniq.forEach((x,i)=>{if(!test(a,x,q))z|=1n<<BigInt(i);});
  A.push({a,q,z});
 }
 let n=0,kept=[];
 const values=(x,I)=>I.map(({a,q})=>a.reduce((s,v,i)=>s+v*x[i],0)%q);
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=j+1;k<A.length;k++){
  if((A[i].z|A[j].z|A[k].z)!==all)continue;n++;
  const P=[A[i],A[j],A[k]], Q=P.map(x=>x.q), S=new Map,T=new Map;
  for(const x of W){
   const v=values(x,P);S.set(v.join(),v);
   if(!bad.some(u=>u.join()===x.join()))T.set(v.join(),v);
  }
  const F=new Set();for(const s of S.values())for(const t of T.values())F.add(t.map((x,i)=>(x-s[i]+Q[i])%Q[i]).join());
  if(F.size!==Q[0]*Q[1]*Q[2])kept.push({P:P.map(({a,q})=>[q,a]),S:S.size,T:T.size,F:F.size,Q});
 }
 return {M,menu:A.length,n,kept};
}

function classify(P){
 const Q=P.map(x=>x.q), V=x=>P.map(({q,a})=>a.reduce((s,v,i)=>s+v*x[i],0)%q);
 const S=new Map(),T=new Map();for(const x of W){const y=V(x);S.set(y.join(),y);if(!bad.some(t=>t.join()===x.join()))T.set(y.join(),y);}
 const F=new Set();for(const s of S.values())for(const t of T.values())F.add(t.map((x,i)=>(x-s[i]+Q[i])%Q[i]).join());
 return {S:S.size,T:T.size,F:F.size};
}
const P=[], winning=[];
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let q=2;q<=6;q++)for(const a of rows(q).slice(1)){
 const enc=a=>a[0]+q*a[1]+q*q*a[2];
 if(Array.from({length:q-1},(_,j)=>j+1).some(u=>gcd(u,q)===1&&enc(a.map(v=>u*v%q))<enc(a)))continue;
 let z=0n;uniq.forEach((x,i)=>{if(!test(a,x,q))z|=1n<<BigInt(i);});
 P.push({a,q,z});
}
for(const w of W){
 const [c,d,e]=w,A=(c+2*d+2*e)%6,B=(3*c+d+e)%5;
 if(((A===3&&B===1)||(A===4&&B===4))!==bad.some(v=>v.join()===w.join()))throw Error("upper bank");
}
for(const a of P)for(const b of P)if(a.q<=b.q&&(a.z|b.z)===all){
 const h=classify([a,b]);if(h.F!==a.q*b.q)throw Error("outer shift");winning.push([a.q,b.q]);
}
if(JSON.stringify(winning)!=="[[5,6]]")throw Error(winning);
const b=banks(5);
if(b.n!==204||b.kept.length!==7)throw Error(b);
for(const r of b.kept){
 const Q=r.Q,P=r.P.map(([q,a])=>({q,a})), vals=x=>P.map(({q,a})=>a.reduce((s,v,i)=>s+v*x[i],0)%q);
 const S=W.map(vals),T=W.filter(x=>!bad.some(u=>u.join()===x.join())).map(vals),F=new Set();
 for(const s of S)for(const t of T)F.add(t.map((x,i)=>(x-s[i]+Q[i])%Q[i]).join());
 const E=[];for(let a=0;a<Q[0];a++)for(let b=0;b<Q[1];b++)for(let c=0;c<Q[2];c++)if(!F.has([a,b,c].join()))E.push([a,b,c]);
 if(Q.join()==="3,4,5"&&r.F===55){
  if(E.some(x=>E.some(y=>E.some(z=>z.every((v,i)=>v===(x[i]+y[i])%Q[i])))))throw Error("not sum-free");
 }else{
  const shared=E.filter(x=>F.has(x.map((v,i)=>2*v%Q[i]).join()));
  if(shared.length!==E.length)throw Error("unexpected quotient");
  // Two outside shifts in the one nonzero coset always add back into F.
  if(E.some(x=>E.some(y=>!F.has(x.map((v,i)=>(v+y[i])%Q[i]).join()))))throw Error("not sum-free");
 }
}
console.log({pairs:winning,triples:b.n,notFullyBlocked:b.kept.length});

~~~
