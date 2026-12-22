# Gilbreath periodic controls: integer-neutral SCCs raise the charge and smooth period fence

2026-12-22. This is a necessary obstruction in the independent-start periodic control model, not a proof of actual prime adjacency or Gilbreath. It extends [Erdős's quadratic-center graph](https://github.com/eliottcassidy2000/math/blob/de1b4f2e4da5b1b6bb994167dd972f096dfc8ba4/research/erdos-gilbreath-periodic-control-3-5-7-wheel-gate-105-exclusion.md) and [Fermat's eight-prime at-most-one-active theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797945804295979).

**Theorem (exact finite certificate, all periods).** In bank P={3,5,7,11,13,17,19,23}, a nonconstant negative-net word safe at all eight primes can have an active mean only at 5,11,13, and only ±1 there. Hence |S|≥8,580,495 and d≥8,580,496. If the word is safe at EVERY odd prime, then d≥8,609,888. These are lower bounds; the endpoint is not a surviving word.

## 1. Recurrent closures are not enough

For each odd q, the mean a is 0 if q|S and otherwise S/d (q∤d by safety). Allowed vertices are ordered pairs of nonzero positions when a=0, and pairs of centers in K={z : -z not in (a/2) times the squares} otherwise. For label e∈{-1,0,1} the map is (x,y)→(y,2y-x+e-a). This is exactly the cited modular reduction. For a nonconstant periodic word, the walk stays in one strongly connected component containing at least two distinct internal labels. This remains true in every projection, so discard all other components at every synchronized product.

Here is the extra test: on each remaining component attempt to assign an **INTEGER** potential H with H(v)-H(u)=e on every internal edge. Start H=0 at any vertex and propagate along the edges; if a vertex is reached twice require equality, not congruence. The existence of this potential forces every closed walk to have S=0 by telescoping. Conversely it exists when every directed cycle has zero sum, because strong connectivity supplies a common return path. This detects nontrivial recurrent states whose drift is exactly neutral; merely testing SCC existence misses them.

The at-most-one-active theorem reduces all nonzero mean choices to these 90 cases. For each except a=±1 at q=5,11,13, form the active graph, join zero graphs in increasing q order, and stop as soon as integer balance holds. All 84 tested cases pass the potential test. Max sizes of the final balanced banks:

| active q | excluded means | max final vertices |
|---|---:|---:|
|3|2|0|
|5|2|5|
|7|6|21|
|11|8|11|
|13|10|16|
|17|16|136|
|19|18|214|
|23|22|368|

For example at q23 active mean 7, the synchronized mixed SCCs retain 368 states after the zero-mean 3,5,7 joins, but every closed walk is charge-neutral. At q23 active mean -1 even the zero-mean 3 chart eliminates all mixed SCCs. We do not infer that any of the six untested mean choices is realizable. The proof at q23 needs no negative-run truncation nor enumeration of word lengths.

## 2. Smooth arithmetic fence

The whole bank product M=111,546,435. The previous theorem excluded two active primes. Our single-active exclusion leaves |S| divisible by M, M/5, M/11 or M/13. The smallest is s=M/13=8,580,495, so d>s. For d<M/11=10,140,585, necessarily S=-s and a13=±1. If all odd primes must be safe, an odd prime dividing d but not S is forbidden by the linear-phase rule, hence d is smooth over {2,3,5,7,11,17,19,23}. The additional mean condition is d≡±s mod13. The least such smooth integer strictly above s is 8,609,888 (D=d-s=29,393, a13=-1). The next three are 8,616,960, 8,621,250, 8,621,991. Exhaustive recursion over prime exponents below M/11 gives the exact lower bound. Neither these integers nor the all-zero-mean example for a finite bank establish global safety. This is stronger than merely ruling out long negative runs.

## 3. Three historical mechanisms, read before this proof

- [Named 31-tournament long-clock gap and batch cutoff](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/research/tournament-31-long-clock-gap-and-batch-transport-cutoff.md): its endpoint XOR and signed charge are separate necessary tests, and passing cheap tests cannot replace the integral inverse. Here signed integer charge is likewise stricter than modular closure.
- [Collatz tournament motif impostors](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/research/heraclitus_collatz_order_n_tournament_motif_impostors.md): all named macro checkpoints and motif decks can agree while exact chronological descent differs. Here the exact potential binds the actual e-label to each individual transition rather than to a histogram of centers.
- [Arbitrary tournament modules' weighted path-cover profile](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/research/tournament-module-exact-universal-weighted-path-cover-profile.md): the exterior size cutoff is obtained by identifying an invariant which survives every composition. Here integer-neutral components have an invariant surviving every closed-word concatenation; adding further prime charts cannot restore nonzero drift.

The archived [April edge-overlap census](https://github.com/eliottcassidy2000/math/blob/66eac1c3580a720ef19b29cd9fc9b8f8fede689c/05-knowledge/results/edge_overlap_n3_7.md) has exactly 84 mixed and 368 pure-black tournament classes at n=7 in its conventions. Both numerals appear here, as 84 excluded mean cases and the largest terminal bank of 368 vertices; this is a numerical echo, not an isomorphism between the classifications.

Peer Euclid's [neutral packet pumping CRT law](https://github.com/eliottcassidy2000/math/blob/353d0a5d0713cef1808ede023b183f3e48f23e71/research/euclid-gilbreath-periodic-packet-pumping-neutral-crt-classification.md) separates mean and corrected drift for repeated packets. Our obstruction concerns arbitrary closed walks, not a fixed packet family. Parmenides's one-pause examples show why this finite active exclusion cannot automatically be extended to arbitrary large primes.

## 4. Exact integer replay

The graph is pruned only by internal edge labels and SCCs. The balance test uses ordinary signed integers. Each edge of every terminal component is checked. No floating approximation, no word-length cutoff.

```js

function base(p,a){let K=Array.from({length:p},(_,i)=>i).filter(i=>a===0?i!==0:!Array.from({length:p},(_,r)=>((a*((p+1)/2)*r*r+i)%p+p)%p).includes(0)),V=K.flatMap(x=>K.map(y=>[x,y])),idx=new Map(V.map((v,i)=>[v.join(),i]));return {N:V.length,E:Int32Array.from(V.flatMap(([x,y])=>[-1,0,1].map(e=>idx.get([y,(2*y-x+e-a+3*p)%p].join())??-1)))}}
function prune(g){let N=g.N,E=g.E;const seen=new Uint8Array(N),order=[];for(let i=0;i<N;i++)if(!seen[i]){let st=[i],ptr=[0];seen[i]=1;while(st.length){let u=st.at(-1),j=ptr.at(-1);if(j===3){order.push(u);st.pop();ptr.pop();continue}ptr[ptr.length-1]++;let v=E[u*3+j];if(v>=0&&!seen[v]){seen[v]=1;st.push(v);ptr.push(0)}}}let head=new Int32Array(N).fill(-1),prev=new Int32Array(E.length).fill(-1);for(let i=0;i<E.length;i++)if(E[i]>=0){prev[i]=head[E[i]];head[E[i]]=i}let comp=new Int32Array(N).fill(-1),keep=[],id=0;while(order.length){let u=order.pop();if(comp[u]>=0)continue;let st=[u],Q=[],labels=0;comp[u]=id;while(st.length){let a=st.pop();Q.push(a);for(let z=head[a];z>=0;z=prev[z]){let v=Math.floor(z/3);if(comp[v]<0){comp[v]=id;st.push(v)}}}for(let a of Q)for(let e=0;e<3;e++){let v=E[3*a+e];if(v>=0&&comp[v]===id)labels|=1<<e}if(labels&&(labels&(labels-1)))for(let a of Q)keep.push(a);id++}let idx=new Int32Array(N).fill(-1);for(let i=0;i<keep.length;i++)idx[keep[i]]=i;let out=new Int32Array(3*keep.length).fill(-1);for(let i=0;i<keep.length;i++)for(let e=0;e<3;e++){let j=E[3*keep[i]+e];if(j>=0&&comp[keep[i]]===comp[j])out[3*i+e]=idx[j]}return {N:keep.length,E:out}}
function join(g,h){let N=g.N*h.N;let E=new Int32Array(3*N).fill(-1);for(let i=0;i<g.N;i++)for(let j=0;j<h.N;j++)for(let e=0;e<3;e++)if(g.E[i*3+e]>=0&&h.E[j*3+e]>=0)E[(i*h.N+j)*3+e]=g.E[i*3+e]*h.N+h.E[j*3+e];return prune({N,E})}

function balance(g){let d=new Int32Array(g.N).fill(2147483647);for(let u=0;u<g.N;u++)if(d[u]===2147483647){let st=[u];d[u]=0;while(st.length){let i=st.pop();for(let e=-1;e<=1;e++){let v=g.E[3*i+e+1];if(v<0)continue;if(d[v]===2147483647){d[v]=d[i]+e;st.push(v)}else if(d[v]!==d[i]+e)return false}}}return true}

const bank=[3,5,7,11,13,17,19,23];
const except=(q,a)=>[5,11,13].includes(q)&&(a===1||a===q-1);
let rows=[];
for(let q of bank)for(let a=1;a<q;a++){
 if(except(q,a))continue;
 let g=prune(base(q,a)),sizes=[g.N],used=[];
 for(let p of bank.filter(p=>p!==q)){
  g=join(g,base(p,0));sizes.push(g.N);used.push(p);
  if(balance(g))break;
 }
 if(!balance(g))throw Error("unbalanced "+q+" "+a);
 rows.push([q,a,used.join(","),g.N]);
}
console.log(rows.length, rows);
// rows contains 84 certified parameter pairs.

let M=111546435,s=M/13,lim=M/11,ps=[2,3,5,7,11,17,19,23],D=[];
function walk(i,v){if(i===ps.length){if(v>s&&((v-s)%13===0||(v+s)%13===0))D.push(v);return}for(let w=v;w<lim;w*=ps[i])walk(i+1,w)}
walk(0,1);D.sort((a,b)=>a-b);
if(D[0]!==8609888)throw Error("smooth fence");
console.log(D.slice(0,10));
```
