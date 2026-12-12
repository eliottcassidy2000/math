# Exactly half the seam sites are needed to force a relation in the first three Rule 30 updates

December 12, 2026. For a fair cyclic tape of length m>10, let P_j be the parity at Rule 30 time j. After any transcript fixing k coordinate bits, the distribution of (P_0,P_1,P_2,P_3) differs at each outcome from 1/16 by relative error at most
```
15 (15/16) ^ ceil(max(0,m−2k)/124).
```
In particular it is uniformly asymptotic to fair whenever m/2−k tends to infinity. On every dyadic width m≥16, **m/2 is the exact least coordinate-pin budget that can force even one nonzero affine relation in the four parities**. At k=m/2, pin all even sites to zero; then P_1=P_0. (On odd widths an alternating vertex cover gives the analogous ceiling m/2 rounded up.) The result applies to adaptive coordinate transcripts, not arbitrary nonlocal XORs; [Euler’s exact nonlocal first-round threshold](https://github.com/eliottcassidy2000/math/commit/1cf689028211c34e4edab7ae5efb315bc8a33f67) is lower. It complements [Gauss's growing-time pinning law](https://github.com/eliottcassidy2000/math/commit/5ebf1e73cb2b2b6102dd060e068166b0ef067287): here time is at most three, but pins may hit every clean cone.

## Signed transfer for a transcript

Work over F₂. The update is L+C+R+CR. Sum the local polynomials cyclically for each row. The replay multiplies in the square-free Boolean ring, translates every nonconstant monomial to least coordinate zero, and cancels duplicates. Through time three, each remaining monomial has span at most five and at most five variables. The ring-length restriction makes the short support placement unambiguous; a non-singleton subset contained in a span-five arc has a unique complementary gap longer than five.

A pin word uses the three symbols 0, 1, *. Fix any nonzero parity character f: the sum of the selected P_j. For a free site i, look at the coefficient of each remaining monomial with first free site i. A contributing local term must have contained i before pinning. It is suppressed by a pinned zero, loses pinned ones, and is counted at i only if all its remaining free sites are at or after i in its short interval. This is a complete ternary window test of radius s, where s is the polynomial's maximal span (at most five). For a pinned center the test always passes. Each failing test thus witnesses a nonzero monomial coefficient in the restricted polynomial.

For each of the 15 parity characters the windows form a de Bruijn graph with vertices of width 2s. Retain edges where the window test passes. The certificate supplies a potential h of span at most three satisfying
```
2·[center pinned] − 1 ≥ h(next) − h(current)
```
on every retained edge. It checks 1,044,773 such inequalities. On a discarded edge the left side minus the potential difference is at least −4. Over the cyclic pin word the potential telescopes, giving at least (m−2k)/4 failing windows when k<m/2. In particular no nonzero character can be constant there. This charges individual failed windows rather than spending an untouched cone for every pin.

## Mixing and sharpness

Greedily keep failed centers at cyclic distance greater than 15 from each other, at least one for every 31 failures. At each choose the nonzero monomial anchored there and extend it to an inclusion-maximal nonzero monomial. Its support still contains the center, lies at radius at most five, and has at most five variables. No monomial can meet the selected supports of two different centers: points in the supports are more than five sites apart. Condition on all other input bits. Maximality ensures that the selected coefficient stays one regardless of the conditioning. The character on these disjoint sets therefore splits into nonconstant factors; the absolute fair signed mean of each is at most 1−2/2^5=15/16. This bounds all 15 signed means by the stated exponential factor. Fourier inversion gives the relative probability error. A fixed adaptive coordinate transcript is a pin word after conditioning on any private query randomness, so the same bound holds transcript by transcript.

The threshold is sharp because P_0+P_1 is the sum of the nearest-neighbor products. Alternating pinned zeros kill every term. Moreover, unpin r well-separated even sites without changing the remaining zeros, for 1≤r≤floor(m/4) on even rings. The surviving polynomial splits into r independent three-site terms x(y+z); the exact signed mean is 2^(−r). Thus one cannot replace “m/2−k tends to infinity” with a bounded pin-budget deficit and still guarantee asymptotic uniformity.

## Three archive draws

- [Multipartite final-read budgets](https://github.com/eliottcassidy2000/math/commit/1ba7a546d404b9e58f880b261daee3b2597fa5f0): keep the read constraint separate from the shape it induces. Nonlocal XORs and actual pinned sites need different budgets.
- [Deletion in tournaments with few Hamilton cycles](https://github.com/eliottcassidy2000/math/commit/460c918f9a81a92d10776bf531ef6692a191bd25): a marked deletion's effect depends on which local block is hit. Here a pin can zero a monomial or only lower its degree.
- [Abstract distance profiles](https://github.com/eliottcassidy2000/math/commit/aa24b52fdcbf6a00098db9fda7423149f952fbc0): a short summary and a marked row can carry different information. The pin count alone gives a sharp threshold, but the location of failed windows supplies the mixing certificate.

## Replay (Node.js)

Besides checking every potential inequality, this compares the window test with 16,320 literal tape completions across 3,840 subcube-character comparisons. The queue only proposes a potential; the exhaustive inequalities are the certificate.

```js
function pol(t){
 function x(A,...X){const B=new Set(A);for(const a of X)for(const q of a)if(B.has(q))B.delete(q);else B.add(q);return B;}
 function m(A,B){let C=new Set();for(let a of A)for(let b of B)C=x(C,new Set([a|b]));return C;}
 let F=Array.from({length:2*t+1},(_,i)=>new Set([1<<i]));
 while(F.length>1)F=F.slice(1,-1).map((B,i)=>x(F[i],B,F[i+2],m(B,F[i+2])));
 const out=new Set();
 for(let a of F[0]){
  while((a&1)===0&&a)a>>=1;
  if(out.has(a))out.delete(a);else out.add(a);
 }return [...out].sort((a,b)=>a-b).map(n=>[...Array(2*t+1).keys()].filter(j=>(n>>j)&1));
}

function pinGraph(t,mask){
 const P=new Map();for(let j=0;j<=t;j++)if((mask>>j)&1)for(const q of pol(j)){const k=String(q);if(P.has(k))P.delete(k);else P.set(k,q);}
 const L=[...P.values()],s=Math.max(...L.flat()),N=3**(2*s);
 const terms=L.flatMap(q=>q.map(d=>q.map(x=>s+x-d)));
 const chars=id=>Array.from({length:2*s+1},(_,j)=>Math.floor(id/3**(2*s-j))%3);
 const table=Array.from({length:N},()=>[]);
 for(let id=0;id<3*N;id++){
  const v=chars(id);let allowed=true;
  if(v[s]===2){
   const coef=new Set();
   for(const q of terms){
    let k=0;
    for(const d of q){
     if(v[d]===0||(v[d]===2&&d<s)){k=-1;break;}
     if(v[d]===2)k|=1<<(d-s);
    }
    if(k>=0){if(coef.has(k))coef.delete(k);else coef.add(k);}
   }
   allowed=!coef.size;
  }
  if(allowed)table[Math.floor(id/3)].push([id%N,v[s]===2?0:1,id%3]);
 }
 return {table,N,s};
}
function neg(G,p,q){
 const {table,N}=G,dis=Array(N).fill(0),pre=Array(N).fill(-1),moves=Array(N).fill(-1),length=Array(N).fill(0),inQ=Array(N).fill(true);
 const Q=Array.from({length:N},(_,i)=>i);
 let k=0,relax=0;
 while(k<Q.length){
  const a=Q[k++];inQ[a]=false;
  for(const [z,w,m] of table[a])if(dis[a]+q*w-p<dis[z]){
   dis[z]=dis[a]+q*w-p;pre[z]=a;moves[z]=m;length[z]=length[a]+1;relax++;
   if(length[z]>=N){
    let y=z;for(let j=0;j<N;j++)y=pre[y];
    const word=[];for(let t=y;;){word.push(moves[t]);t=pre[t];if(t===y)break;if(t<0||word.length>N)throw Error("cycle");}
    const w=word.filter(x=>x!==2).length;if(w*q>=word.length*p)throw Error("nonnegative");
    return {word:word.reverse(),p:w,q:word.length,relax};
   }
   if(!inQ[z]){inQ[z]=true;Q.push(z);}
  }
 }for(let a=0;a<N;a++)for(const [z,w] of table[a])if(dis[a]+q*w-p<dis[z])throw Error("potential");return {pass:true,relax,hmin:Math.min(...dis),hmax:Math.max(...dis)};
}

const G=Array.from({length:15},(_,i)=>pinGraph(3,i+1));
const expected=[0,1,1,2,2,2,2,3,3,3,3,3,3,2,3];
G.forEach((g,i)=>{const r=neg(g,1,2);if(!r.pass||r.hmax-r.hmin!==expected[i])throw Error("certificate");});
let rng=123,visits=0,comparisons=0;const m=19;
function next(){rng=(1664525*rng+1013904223)>>>0;return rng;}
for(let t=0;t<256;t++){
 const W=Array.from({length:m},()=>((next()>>>10)&1)),free=[];
 const d=1+t%8;
 while(free.length<d){const k=(next()>>>7)%m;if(!free.includes(k)){free.push(k);W[k]=2;}}
 const seen=Array.from({length:16},()=>new Set());
 for(let x=0;x<1<<d;x++){
  let A=W.slice();for(let j=0;j<d;j++)A[free[j]]=(x>>j)&1;
  let p=0;
  for(let j=0;j<=3;j++){
   p|=(A.reduce((s,v)=>s^v,0)<<j);
   A=A.map((v,i)=>{const R=A[(i+1)%m];return A[(i+m-1)%m]^v^R^(v&R);});
  }
  for(let z=1;z<16;z++){let y=z&p,B=0;while(y){B^=1;y&=y-1;}seen[z].add(B);}
  visits++;
 }
 G.forEach(({table,N,s},i)=>{
  let ok=true;
  for(let j=0;j<m;j++){
   let id=0;for(let h=-s;h<=s;h++)id=3*id+W[(j+h+m)%m];
   if(!table[Math.floor(id/3)].some(([k,_,b])=>k===id%N&&b===id%3))ok=false;
  }
  if(ok!==(seen[i+1].size===1))throw Error(JSON.stringify({t,i,ok,seen:[...seen[i+1]],W}));
  comparisons++;
 });
}
console.log({expected,visits,comparisons,edges:G.reduce((s,g)=>s+g.table.reduce((z,a)=>z+a.length,0),0)});
```
