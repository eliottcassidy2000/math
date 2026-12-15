# Span 498: one wrong residue answer and arbitrary later gateway outages

The [clean outage frontier](https://github.com/eliottcassidy2000/math/blob/70a77d1596dddd78c22a2caba80ab66e0b847ee8/research/gilbreath_span_498_gateway_outage_frontier_20261215.md) allows the destination answers to be correct. The [five-round one-lie calculation](https://github.com/eliottcassidy2000/math/blob/b4eccbbb8d3317546c99a9988b6d754492b045fc/research/weil_gilbreath_span_498_one_wrong_gateway_read.md) gives a separate fault model. Combine both at the **six-round deadline**, on the same 432 destinations and 90 gateways. Fix the multiset of residue queries, allow at most one arbitrary wrong answer, then reveal a set of unavailable gateways. A viable choice must work for all destinations consistent with the noisy report.

**Exact robust redundancy.** Entries are minimum numbers of common gateways guaranteed by an optimal fixed query multiset. Subtract one to get the number of adversarial outages tolerated.

| Fixed reads | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
|--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| No hole | 7 | 7 | 7 | 10 | 10 | 14 | 15 | 17 | 18 | 21 | 21 | 22 | 25 | 25 | 25 | 27 |
| Correct hole supplied | 7 | 7 | 7 | 10 | 11 | 15 | 16 | 17 | 18 | 24 | 27 | 27 | 27 | 27 | 27 | 27 |

Full destination knowledge cannot guarantee 28 because one destination has only 27 individually feasible gateways. The **first** robust guarantee of all 27 takes 15 reads without the hole (tripling each of 97,101,107,127,137), but only 10 with it (89 and 137 once, 97,101,107,127 twice). Both banks are unique up to order. Five distinct reads of 97,101,107,127,137 already guarantee 14 without the hole and 15 with it, with one answer possibly wrong.

## Compress the noisy observation, not the choice set

Intersect gateway masks within each exact report fiber first. Any fixed read multiplicity greater than three can be replaced by three: at most one lie guarantees majority, from which synthetic repeated copies can be reconstructed. A query constant on every destination can be simulated with truthful answers and dropped. There are six nonconstant residues here, so there are 4^6 banks with multiplicities 0,…,3.

There are two remaining types of report after taking triple majorities.

1. **All doubled places report equal values:** both occurrences agree only when the value is true. A sole wrong answer may be at any singly queried place. Form a radius-one star in these coordinates while fixing all doubled places, tripled places, and the supplied hole. Intersect the gateway masks over the entire star, not just pairs.
2. **One doubled place disagrees:** either reported value can be true, and the error is spent. Keep every other reading fixed. Intersect at most two exact fiber masks, one for each possible true value at the split place. If only one reported value is possible, it costs no more than the corresponding exact fiber.

A corruption outside the global alphabet is never a true value for that column. In the first case replacing it by any in-alphabet value can only enlarge its candidate set, so the worst redundancy is realized with the finite allowed alphabets. A feasible triple majority, with one dissent, similarly can only shrink the unanimous candidate set. These arguments give an exact enumeration.

## Replay

Run the [pinned pair enumerator](https://github.com/eliottcassidy2000/math/blob/614252e2c67a6b3e3bd5996e6660f06c83cabb42/research/gilbreath-span-498-blocker-batching-exact-graph-metric.md) with `return q;` immediately before its optional distance block and end it with `const states=component(R,O);`. Add the [pinned triple enumerator](https://github.com/eliottcassidy2000/math/blob/9da898f637e9c48c726105b7de2331c3130c596f/research/gilbreath-span-498-full-triple-closure.md) through `const G=...` and the [deadline replay](https://github.com/eliottcassidy2000/math/blob/f7efa374110c17c98a6726b4d1f93e87b3b079b6/research/weil_gilbreath_span_498_minimum_gateway_menu_and_reads.md) through formation of `gate` and `h`. The following then checks 104 banks independently against explicit enumeration of every one-answer edit and reproduces the independently published clean frontier as a control.

```js
const data=(()=>{
 const distBank=[...gate].map(([g,c])=>[...dist(g).slice(n)].map(x=>x+c));
 const C=P.map((p,i)=>[p,i]).filter(([,i])=>q.slice(n).some(s=>s[i]!==q[n][i]));
 const B=q.slice(n).map(s=>C.map(([,i])=>s.charCodeAt(i)));
 return {distBank,C,B,H:[...h.slice(n)]};
})();
const result=(data=>{
const {distBank,C,B,H}=data;
const A=B.map((_,i)=>distBank.reduce((m,row,j)=>m|(row[i]<=6?(1n<<BigInt(j)):0n),0n));
const all=(1n<<BigInt(distBank.length))-1n;
const alphabet=C.map((_,j)=>[...new Set(B.map(x=>String.fromCharCode(x[j])))]);
const pop=x=>{let z=0;for(;x;x&=x-1n)z++;return z;};
const maskcount=new Map();
function popMemo(x){if(!maskcount.has(x))maskcount.set(x,pop(x));return maskcount.get(x);}
function solve(w,marked,lie=true){
 const J=w.flatMap((v,j)=>v?[j]:[]), G=new Map(), base=marked?1:0;
 for(let i=0;i<B.length;i++){
  const k=(marked?String.fromCharCode(H[i]):"")+String.fromCharCode(...J.map(j=>B[i][j]));
  G.set(k,(G.get(k)??all)&A[i]);
 }
 let best=27;
 const tally=m=>{best=Math.min(best,popMemo(m));};
 for(const x of G.values())tally(x);
 if(!lie)return best;
 const star=new Map(G);
 for(let i=0;i<J.length;i++){
  const j=J[i],at=i+base;
  if(w[j]===1){
   for(const [k,g] of G)for(const y of alphabet[j])if(y!==k[at]){
    const v=k.slice(0,at)+y+k.slice(at+1);
    star.set(v,(star.get(v)??all)&g);
   }
  }else if(w[j]===2){
   const groups=new Map();
   for(const [k,g] of G){
    const z=k.slice(0,at)+k.slice(at+1);
    let a=groups.get(z);if(!a)groups.set(z,a=[]);
    for(const x of a)tally(x&g);
    a.push(g);
   }
  }
 }
 for(const m of star.values())tally(m);
 return best;
}
function direct(w,marked){
 const J=w.flatMap((v,j)=>Array(v).fill(j)), reps=new Map();
 for(let i=0;i<B.length;i++){
  const pre=marked?String.fromCharCode(H[i]):"";
  const k=J.map(j=>String.fromCharCode(B[i][j]));
  const add=()=>{const key=pre+k.join("");reps.set(key,(reps.get(key)??all)&A[i]);};add();
  for(let j=0;j<J.length;j++){
   const a=k[j];
   for(const b of alphabet[J[j]])if(a!==b){k[j]=b;add();}
   k[j]=a;
  }
 }
 return [...reps.values()].reduce((a,b)=>Math.min(a,popMemo(b)),27);
}
function frontier(marked){
 const best=Array(19).fill(0), cnt=Array(19).fill(0), ex=Array(19).fill(null);
 const clean=Array(7).fill(0);
 for(let z=0;z<4**C.length;z++){
  const w=C.map((_,i)=>(z>>(2*i))&3),k=w.reduce((s,v)=>s+v,0);
  const v=solve(w,marked);
  if(z%79===0&&v!==direct(w,marked))throw Error("uncollapsed mismatch");
  if(w.every(x=>x<=1))clean[k]=Math.max(clean[k],solve(w,marked,false));
  if(v>best[k]){best[k]=v;cnt[k]=0;}
  if(v===best[k]){cnt[k]++;ex[k]=w;}
 }
 return {best,cnt,ex,clean};
}
return {unmarked:frontier(false),marked:frontier(true)};

})(data);
const X=result.unmarked,Y=result.marked;
if(String(X.best.slice(0,16))!=="7,7,7,10,10,14,15,17,18,21,21,22,25,25,25,27")throw Error("unmarked");
if(String(Y.best.slice(0,11))!=="7,7,7,10,11,15,16,17,18,24,27")throw Error("marked");
if(X.cnt[15]!==1||String(X.ex[15])!=="0,3,3,3,3,3")throw Error("unmarked bank");
if(Y.cnt[10]!==1||String(Y.ex[10])!=="1,2,2,2,2,1")throw Error("marked bank");
if(String(X.clean)!=="7,10,11,18,25,27,27"||String(Y.clean)!=="7,10,13,18,27,27,27")throw Error("clean replay");
```

**Archive routes.** The [Catalan subset-profile register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-minimum-loss-subset-profiles.md) retains more than a single optimum. The [Project 11 packet-split test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a1c82685c380935f5e807f31b73e873a55612a3e/sources/project11-packet-split-unique-reconstruction.md) makes the unit of corruption explicit. The [path-mask verifier](https://github.com/eliottcassidy2000/abstract-structures/blob/e19a7ecf9bbc013698f0b3159be8f6b808e27e85/translations/gilbreath/near-sharp-branch-vertex-and-path-mask.md) quotients concrete witnesses by precisely what they affect. In this test only the observation can be compressed; an outage adversary depends on the *whole common choice set*. This is a finite residue result, not an adaptive optimum or a prime-occurrence claim.
