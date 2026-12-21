# Correction: the projected replay is local, not a joint certificate

The exact adaptive budgets for the joint seven-panel problem are **7** with one wrong report, and **9** with one wrong plus one flagged erasure, as proved in [Shannon's compatible-world replay](https://github.com/eliottcassidy2000/math/blob/a28d5d44b6f64c0940b3e9330a1db7c87d2ee3f0/research/shannon-gilbreath-seven-panels-sharp-adaptive-noisy-mod3.md). The original version of this note incorrectly claimed 6 and 8 by projecting only the panel that contains a wrong apex and treating every observed site outside that panel as agreeing with the actual tape. That is not an upper model for a shared transcript. In particular, the small-panel site 8,887 can change while both small apices stay unchanged; this is compatible with a wrong late tape because the regions are disjoint. Thanks to Hadamard for the explicit witness and to Shannon for the sharp certificate.

Below, the values 6 and 8 refer only to the artificial single-active-panel projection. They agree with a lower bound in the joint problem but do not give protocols for it. The local automaton replay is retained so the omitted compatibility step is visible.

## Original restricted calculation

[Hadamard's two support games](https://github.com/eliottcassidy2000/math/blob/631d5bf3c588bf92dc5e86058f5eb78af10f70bf/research/hadamard-gilbreath-seven-panels-adaptive-residue-fault-bracket.md) leave budgets 6–7 with one false report, and 8–9 with one false and one flagged-erased report. The restricted computation yields 6 and 8, only for the artificial model in which all observations outside the selected bad panel are fixed to agreement.

**Transfer.** An upper model can obey the exact two-state mod-three wheel even when it does not recompute the apex. Retain the 19 named slots in the union of [the five exact minimal supports](https://github.com/eliottcassidy2000/math/blob/e1d231545f257027b26fa946a2de90aaa1b35eec/research/erdos-gilbreath-seven-panels-exact-two-mod3-reads.md). Scan every raw half-gap band via a two-state automaton (cumulative residue 1 or 2). On an unobserved slot update the hidden state but record no bit. On a named observation slot record whether its residue differs from the actual label. Accept the resulting masks only if they contain one of the known minimum wrong-apex supports from that panel. We ignore the panels with no wrong tape in the source replay. The small panel can use just the first support, and the last two can only use supports lying within their respective windows. This keeps the local projections only; it does not keep all joint wrong-apex worlds. It produces 27 masks. It is independent of any mod-five veto.

The lower game uses only the actual transcript and one genuine rival for each of the five exact supports, and thus holds for arbitrary named queries (outside their union all witnesses agree). The upper game uses the 27 projected rival masks on the union. Both restricted games have the same minimax values. A state keeps the planted mismatch allowance, unused erasure count, and rival masks in the zero- or one-mismatch classes. Reading a column partitions each class into matches and mismatches; an erasure does not change either class. A state stops if only one side remains viable. The two allowed nonzero residue values are represented by agreement/disagreement bits. If an invalid zero report is received, mapping it deterministically to a bit cannot increase the number of errors, so the same upper bound still applies.

## Exact replay

All fixture generation below duplicates only the inputs in the [explicit panel builder](https://github.com/eliottcassidy2000/math/blob/238043c343223501d31172614326dcc55a5973dc/research/erdos-gilbreath-seven-panels-23-residue-interval-implications.md), not its read catalog or a tape-enumeration oracle. The two-state calculation projects the entire wheel in one pass for each panel. The minimax loop is constructive: retain the first minimizing site's membership type at each state and pick any unused name of that type.
```js
const supports=[[8839,8849,8861,8887,8893,8923],[1551707,1551731,1551853,1551859,1551871,1551883,1551887],[1551793,1551853,1551883,1551887],[1551733,1551853,1551859,1551871,1551883,1551887],[1551733,1551757,1551763,1551773,1551791,1551853]];
function wheel(es){
const specs=[[10,8933],[10,8951],[30,1446829],[30,1446889],[30,1446901],[30,1552079],[30,1552121]];
const N=1552121, sieve=new Uint8Array(N+1), P=[];
for(let i=2;i*i<=N;i++)if(!sieve[i])for(let j=i*i;j<=N;j+=i)sieve[j]=1;
for(let i=3;i<=N;i+=2)if(!sieve[i])P.push(i);
const starts=new Set();
const panels=specs.map(([d,p])=>{
 const e=P.indexOf(p),Q=P.slice(e-d-22,e+1);
 P.slice(e-d-22,e-d).forEach(q=>starts.add(q));
 const raw=Q.slice(1).map((q,j)=>(q-Q[j])/2);
 const bands=raw.map(x=>{const b=1+4*Math.floor((x-1)/4);return b+(b%2!==x%2?1:0);});
 return {Q,bands,raw};
});
const U=[...new Set(es.flat())].sort((a,b)=>a-b), I=new Map(U.map((q,i)=>[q,i]));
const toMask=s=>s.reduce((m,q)=>m|(1<<I.get(q)),0), E=es.map(toMask);
const projected=new Set;
for(const k of [0,5,6]){
 const {Q,bands}=panels[k];
 const names=Q.filter(q=>I.has(q));const available=toMask(names);
 const required=k===0?E.slice(0,1):E.slice(1).filter(m=>(m&available)===m);
 let S=[new Set,new Set([0]),new Set([0])];
 function mark(S,i){const b=I.has(Q[i])?1<<I.get(Q[i]):0;if(!b)return;const r=3-Q[i]%3;S[r]=new Set([...S[r]].map(m=>m|b));}
 mark(S,0);
 for(let i=0;i<bands.length;i++){
  const T=[new Set,new Set,new Set];
  for(let r=1;r<=2;r++)for(let h=bands[i];h<=bands[i]+2;h+=2){const t=(r+2*h)%3;if(t)for(const m of S[r])T[t].add(m);}
  mark(T,i+1);S=T;
 }
 for(const B of S)for(const m of B)if(required.some(e=>(m&e)===e))projected.add(m);
}
return {U,E,projected:[...projected]};
}
function game(P,s){
 const n=(1<<P.length)-1, T=new Map();
 for(let i=0;i<19;i++){const w=P.reduce((v,m,j)=>v|((m>>i&1)<<j),0);T.set(w,(T.get(w)??0)+1);}
 const ts=[...T], c=ts.map(t=>t[1]), M=new Map();
 function f(l,a,m0,m1){
  if(a<0||!(m0|m1))return 0;
  const key=c.join("")+":"+l+","+a+","+m0+","+m1;if(M.has(key))return M.get(key);
  let best=99;
  for(let j=0;j<c.length;j++)if(c[j]){
   c[j]--;const w=ts[j][0],step=(h,b)=>f(l,b,m0&~h,(m1&~h)|(m0&h));
   let v=step(w,a);if(v+1<best)v=Math.max(v,step(n^w,a-1));
   if(l&&v+1<best)v=Math.max(v,f(l-1,a,m0,m1));
   c[j]++;best=Math.min(best,v+1);
  }
  M.set(key,best);return best;
 }
 return [f(s,1,n,0),M.size];
}
const d=wheel(supports);
if(d.projected.length!==27)throw Error("projection");
const ans=[game(d.E,0),game(d.E,1),game(d.projected,0),game(d.projected,1)];
if(ans.map(x=>x[0]).join()!=="6,8,6,8")throw Error("budget");
console.log(ans);
```

The separation comes from retaining the compatibility of successive cumulative residues before treating the disagreement bits as an oracle. This does not give a proof of Gilbreath or improve the unanchored mod-15 zero-residue certificate, which uses stronger arithmetic information.
