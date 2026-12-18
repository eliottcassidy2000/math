# Exact geometric reset collisions: seven entries for two coefficients, eighteen for three

Remove the two-width-per-side restriction in the [geometric nine-entry theorem](https://github.com/eliottcassidy2000/math/blob/28c9564f7a9f7b09b89893ca04c18e14a5a11672/research/gilbreath-reset-geometric-progression-minimum-nine.md). Over one rational geometric progression with arbitrary skipped powers, the minimal equal histogram sizes are **7** for matching C and the first inverse-log coefficient, and **18** for matching C and the first two inverse-log coefficients. Both minimal reduced patterns are unique up to common scaling and side exchange, and both are dyadic:
```
two coefficients:
  A: one D, three 8D, three 16D
  B: three 2D, four 64D
three coefficients:
  A: five 2D, three 16D, six 32D, four 64D
  B: one D, six 4D, three 8D, eight 128D
```
The first is smaller than nine because it has five distinct widths across the two sides. The second is larger than the [13-entry mixed-ratio witness](https://github.com/eliottcassidy2000/math/blob/dd9fe53de350a655270ddb1e2402c03a472c7225/research/gilbreath-three-coefficient-thirteen-entry-histogram-collision.md), which is not confined to one geometric progression. These are abstract histograms, not actual periodic tape realizations.

## Integer carries, with no cutoff on the exponents

Cancel common entries. Let P(X)=∑aᵢXⁱ have nonzero constant coefficient, with reciprocals of widths proportional to powers of r=A/B>1 in lowest terms. The [triangular moment transform](https://github.com/eliottcassidy2000/math/blob/a5a75de1d8f5c02dff20dce533260197db0cb21d/research/gilbreath-finite-prefix-reset-all-log-orders-stieltjes.md) reduces the conditions to P(1)=0 and a root of order at least q at X=r, for q matched coefficients. Matching exponent powers i^ℓ for ℓ<q is equivalent to vanishing of ordinary derivatives of order <q (the change from powers to falling factorials is triangular). By the primitive-factor lemma (BX−A)^q divides P over the integers, so A^q divides a₀. Neither reduced side can have one single width, because equality of total mass, mean reciprocal and mean t log t would contradict strict convexity on the other side. Hence |a₀| is at most one less than the mass. At the tested budgets (≤9 for q=2, ≤18 for q=3), the only possible r is 2.

After reading the digits with index <j retain
```
H_l(j) = ∑_(i<j) a_i (i−j)^l 2^i / 2^j,   0≤l<q.
```
These are integers for a true collision: substitute the negative missing tail using the vanishing moments. The update at digit a is:
```
H0' = (H0+a)/2
H1' = (H1−H0−a)/2
H2' = (H2−2H1+H0+a)/2      (only for q=3).
```
Keep separate totals of positive and negative digits, each bounded by the proposed mass. End with all carries zero and equal positive and negative totals. Conversely any finite path accepted by these tests is exactly a collision, by the defining sums. The absolute carries are bounded by twice the proposed mass times max_{k≥1} k^l/2^k, independently of how many powers are skipped. Thus a finite reachable graph replaces the exponent cutoff.

At budget 6 for q=2 there are 75 reachable states and no accept. With budget 7 there are 136 and one sign-normalized accepted path after removing unreachable-to-accept states. For q=3, the budget 17 graph has 4,395 states and none accepts; budget 18 has 6,736 and one sign-normalized accepted path. Their ascending coefficient words are respectively (−4,0,3,3,0,−3,1) and (−8,4,6,3,−3,−6,5,−1). At budgets 8 and 9 for q=2 there are five and ten reduced templates including smaller budgets, with a zero self-loop representing arbitrarily many skipped powers. At the minima no such loop lies on an accepted path. The search stops at a first balanced accept, which is sufficient for minima and the reported q=2 budgets through 9: a nontrivial continuation from that accept is another collision and cannot fit in the remaining mass.

The [tied-width census](https://github.com/eliottcassidy2000/math/blob/63e29318967da1c64599e7db8bc6782f027fa612/research/weil-gilbreath-smallest-two-width-reset-histogram-collisions.md) motivates keeping the labeled support size separate from the mass; the [additive inverse carry atlas](https://github.com/eliottcassidy2000/math/commit/7d5364b2829cc3451b1ae37923641a59a1890f65) motivates the finite state register; and the [normalized inverse proof](https://github.com/eliottcassidy2000/math/blob/83c750a175193cd6026a86b9ced787818eda7729/research/cauchy-gilbreath-sharp-normalized-slope-recovery.md) supplies the extra probability-mass equation rather than dropping it after reweighting.

## Exact replay

```js

{

function graph(M){
 const K=(s,t,p,n)=>[s,t,p,n].join(),S=[{s:0,t:0,p:0,n:0,word:[],edges:[]}],seen=new Map([[K(0,0,0,0),0]]);
 for(let j=0;j<S.length;j++){
  const {s,t,p,n,word}=S[j];
  if(j&&s===0&&t===0&&p===n)continue;
  for(let a=n-M;a<=M-p;a++){
   if(j===0&&a===0)continue;
   const u=s+a,v=t-u;if(u%2||v%2)continue;
   const b=u/2,c=v/2,d=p+Math.max(a,0),e=n+Math.max(-a,0),k=K(b,c,d,e);
   if(!seen.has(k)){seen.set(k,S.length);S.push({s:b,t:c,p:d,n:e,word:word.concat(a),edges:[]});}
   S[j].edges.push([seen.get(k),a]);
  }
 }
 const A=S.flatMap((x,i)=>i&&x.s===0&&x.t===0&&x.p===x.n?[i]:[]);
 const rev=S.map(()=>[]);S.forEach((x,i)=>x.edges.forEach(([j,a])=>rev[j].push(i)));const live=new Set(A),Q=A.slice();
 for(const j of Q)for(const i of rev[j])if(!live.has(i)){live.add(i);Q.push(i);}
 const work=S.flatMap((x,i)=>live.has(i)?[[i,x.word,x.edges.filter(([j])=>live.has(j))]]:[]);
 return {M,states:S.length,accept:A.map(i=>S[i].word),work};
}

function patterns(M){
 const g=graph(M), live=new Map(g.work.map(([i,w,e])=>[i,e])), A=[];
 function go(i,a,S){
  if(S.has(i))throw Error("nonzero cycle");
  const E=live.get(i),w=E.some(([j,a])=>j===i&&a===0)?[...a,"0*"]:a;
  if(!E.length){if(w[0]<0)A.push(w);return;}
  for(const [j,b] of E)if(j!==i)go(j,[...w,b],new Set([...S,i]));
 }
 if(live.size)go(0,[],new Set());
 return {states:g.states,patterns:A};
}

const z=Array.from({length:9},(_,i)=>patterns(i+1));
if(z.map(x=>x.states).join()!=="1,3,3,17,37,75,136,285,490"||
z.map(x=>x.patterns.length).join()!=="0,0,0,0,0,0,1,5,10"||
JSON.stringify(z[6].patterns)!=="[[-4,0,3,3,0,-3,1]]")throw Error("double-root census");
}
{

function graph(M){
 const K=(s,t,u,p,n)=>[s,t,u,p,n].join(),S=[{s:0,t:0,u:0,p:0,n:0,word:[],edges:[]}],seen=new Map([[K(0,0,0,0,0),0]]);
 for(let j=0;j<S.length;j++){
  const {s,t,u:U,p,n,word}=S[j];
  if(j&&s===0&&t===0&&U===0&&p===n)continue;
  for(let a=n-M;a<=M-p;a++){
   if(j===0&&a===0)continue;
   const u=s+a,v=t-u,w=U-2*t+u;if(u%2||v%2||w%2)continue;
   const b=u/2,c=v/2,d=p+Math.max(a,0),e=n+Math.max(-a,0),k=K(b,c,w/2,d,e);
   if(!seen.has(k)){seen.set(k,S.length);S.push({s:b,t:c,u:w/2,p:d,n:e,word:word.concat(a),edges:[]});}
   S[j].edges.push([seen.get(k),a]);
  }
 }
 const A=S.flatMap((x,i)=>i&&x.s===0&&x.t===0&&x.u===0&&x.p===x.n?[i]:[]);
 const rev=S.map(()=>[]);S.forEach((x,i)=>x.edges.forEach(([j,a])=>rev[j].push(i)));const live=new Set(A),Q=A.slice();
 for(const j of Q)for(const i of rev[j])if(!live.has(i)){live.add(i);Q.push(i);}
 const work=S.flatMap((x,i)=>live.has(i)?[[i,x.word,x.edges.filter(([j])=>live.has(j))]]:[]);
 return {M,states:S.length,accept:A.map(i=>S[i].word),work};
}

function patterns(M){
 const g=graph(M), live=new Map(g.work.map(([i,w,e])=>[i,e])), A=[];
 function go(i,a,S){
  if(S.has(i))throw Error("nonzero cycle");
  const E=live.get(i),w=E.some(([j,a])=>j===i&&a===0)?[...a,"0*"]:a;
  if(!E.length){if(w[0]<0)A.push(w);return;}
  for(const [j,b] of E)if(j!==i)go(j,[...w,b],new Set([...S,i]));
 }
 if(live.size)go(0,[],new Set());
 return {states:g.states,patterns:A};
}

const z=Array.from({length:18},(_,i)=>patterns(i+1));
if(z.map(x=>x.states).join()!=="1,3,3,15,23,29,37,97,123,197,257,515,725,1161,1785,3007,4395,6736"||
z.slice(0,17).some(x=>x.patterns.length)||
JSON.stringify(z[17].patterns)!=="[[-8,4,6,3,-3,-6,5,-1]]")throw Error("triple-root census");
}

```
