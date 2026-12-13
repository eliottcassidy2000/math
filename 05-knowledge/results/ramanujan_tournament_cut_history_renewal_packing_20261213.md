# Renewal packing raises the exact cut-history lower bound

For uniform marked physical tournament lines, let c be the limiting optimal mean number of raw chord queries per vertex for exact two-end cut history. Then **c > 1.56860832869**. The proof charges distinct span variables and uses information available for free in a lower-bound argument, so arbitrary adaptive interleaving and zero-error randomization do not evade it. It does not concern interval-parity queries or fully unmarked tournaments.

The setting is Littlewood's [span factorization](https://github.com/eliottcassidy2000/math/blob/3a99c1d8d536a23efae8b8d930c2bdf9252aefe1/research/littlewood_tournament_cut_history_query_optimum_span_factorization_20261213.md): fix all other spans and each remaining cut asks for a signed OR on the s consecutive span-s chords crossing it. Give the complete earlier-span history for free. A cut is active when its shorter-chord bank is monochromatic. For fixed s its bulk density is p_s=2^(2−s(s−1)/2). Distinct components of the interval banks have disjoint independent variables, so their exact mean costs add. The forced outer-forward chord only affects the span of the whole board, not any fixed bulk span below.

## Span three: a renewal lower bound even on large components

Write a 1 at a cut where the two span-two bits coincide and 0 where they differ. These indicators are iid fair bits: any finite consecutive indicator word and one starting chord bit determine the complete span-two word. A component is described by a word w of length d, starting and ending in 1, with no internal 00 and bordered by 00 on both sides. Its exact occurrence density is 2^(-d-4). The sign is preserved across each 1 and reversed at each 0. A simultaneous reversal of all signs has the same expected cost.

Pack disjoint three-variable OR banks greedily, from left to right. The first available 1 is taken, the next two positions are skipped, and then the first 1 is found again. Successive selected starts have iid distance 2+Geom(1/2), mean 4, so their density is exactly 1/4. This greedy rule restarts automatically across components and is maximum-cardinality, by exchanging the first chosen interval for the leftmost one. A single fair three-bit OR takes 7/4 reads. Even after all exterior coordinates are revealed, disjoint OR banks each keep this charge. Hence on the long components charge 7/4 times their total greedy packing density, not 7/12 times the count of active cuts.

On short components compute the exact optimum by recursion on remaining signed OR banks. Each choice of a queried bit averages the two residual costs and adds one; resolved banks are removed, restricted unsatisfied banks shrink, and disjoint residual components are split. Through d=10 their total optimum is 1475390/4194304 and their greedy density is 91/512. Thus c_3 is at least 0.4782252311706543. These span lengths are ordinary fixed spans, with end effects vanishing after division by n.

## Spans four to six: isolated banks, with exact correlated weights

Keep singleton and two-cut components, and apply the old incidence bound only to the leftovers. For s fixed, write A={0} or A={0,j} with 1≤j<s. Every cut outside A within distance s−1 of A must be inactive. Use inclusion–exclusion in that finite forbidden bank F. For each J⊆F the event all cuts in A∪J are active makes their shorter-variable sets individually monochromatic. Intersecting sets must have the same sign, transitively. If their union has u underlying bits and there are g overlap components, the probability is 2^(g−u). If the two designated cuts belong to different overlap components, split this weight equally between equal signs and opposite signs; otherwise all weight goes to equal signs. Signs here are those of the monochrome shorter bank, so switching both to the desired new sign does not change relative signs.

In the span-s bank the optimum for an isolated singleton is a_s=2(1−2^(-s)). For a pair the same fair-bit decision recursion gives its exact optimum, separately for same and opposite signs. Count each component once at its first cut. For leftover cuts, each one costs a_s inside its own bank even if the rest are free, and each chord is charged at most s times; use a_s/s per leftover cut. This does not double-count any variable already charged to a short component. The resulting certified lower contributions are 0.08358143270015717, 0.0065766681266325126 and 0.00022499669583439343 at spans four, five and six respectively. Span two costs one per vertex. Dropping all later positive contributions gives the stated bound.

## Exponential finite-component approximation at every fixed span

A run of s−1 consecutive inactive cuts separates the interval-bank components. For s≥4 each such run occurs with probability at least 1−(s−1)p_s>0 by the union bound; for s=3 its probability is 1/4 by the independent run law. Candidate runs with starts spaced 3s apart depend on disjoint sets of shorter bits, hence occur independently. The probability that a fixed coordinate lies in a component of diameter above D is bounded by 2 times the probability of no successful candidate run before distance D/2−O(s) on one side, exponentially small in D at fixed s. A component never needs more queries than the number of its distinct variables. Therefore summing exact costs on components of diameter at most D gives an exponentially convergent approximation to c_s, improving the inverse-window bound at each fixed span. The separate span tail still has to be controlled before taking s to infinity.

## Source and transfer boundary

The July [metagraph flux archive, THM-785](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/01-canon/theorems/THM-785-cyclic-triangle-flow-on-blue-black-metagraph.md) uses independent literal chord bits before passing to isomorphism and converse. Its flux retains only aggregate endpoint data; the independent bits, not the flux, are what transfer to the exact topology query experiment. As a check against [O'Donnell–Saks–Schramm–Servedio, Theorem 3.1](https://arxiv.org/pdf/cs/0508071), the hybrid-resampling proof charges a query by the probability a fresh coordinate value changes the output. For a single fair OR, all influences agree and the resulting expected-cost lower bound is exactly a_s. For example the ±1 output has variance 4(1−2^(-s))2^(-s), and each coordinate influence in their normalization is 2^(1−s). Applying that lower bound to overlapping banks separately does not make the costs additive; here the renewal packing and the actual isolation events are what ensure disjointness.

## Replay (Node.js)

```js
// Node.js. Exact combinatorial sums; the final rate includes rational divisions by 5 and 6.

function scan(D) {
 const memo=new Map();
 function f(A) {
   if(!A.length)return 0;
   const all=A.reduce((m,x)=>m|(x>>1),0), lsb=all&-all;
   if(lsb!==1){const j=31-Math.clz32(lsb);A=A.map(x=>((x>>1>>j)<<1)|(x&1));return f(A);}
   const key=A.join();if(memo.has(key))return memo.get(key);
   let seen=A[0]>>1,next;
   do {next=seen;for(const x of A)if(seen&(x>>1))next|=x>>1;if(next===seen)break;seen=next;}while(true);
   let cost=Infinity;
   if(seen!==all)cost=f(A.filter(x=>seen&(x>>1)))+f(A.filter(x=>!(seen&(x>>1))));
   else for(let m=all;m;m&=m-1){
     const bit=(m&-m)<<1,L=[],R=[];
     for(const a of A)if(!(a&bit)){L.push(a);R.push(a);}else if(a&1){if((a^bit)>1)L.push(a^bit);}else if((a^bit)>1)R.push(a^bit);
     cost=Math.min(cost,1+(f(L)+f(R))/2);
   }
   memo.set(key,cost);
   return cost;
 }
 const rows=[];let exact=0,pack=0,covered=0;
 for(let d=1;d<=D;d++){
  let count=0,cost=0,np=0;
  for(let x=0;x<2**d;x++){
   const w=x.toString(2).padStart(d,'0');
   if(w[0]!=='1'||w[d-1]!=='1'||w.includes('00'))continue;
   let sign=0, last=-3,A=[];
   for(let i=0;i<d;i++)if(w[i]==='0')sign^=1;else{A.push((14<<i)|sign);if(i-last>=3){last=i;np++;}}
   count++;cost+=f(A);
  }
  const p=2**(-d-4);exact+=p*cost;pack+=p*np;covered+=p*(d+2)*count;
  rows.push({d,cost,count,np,exact,pack,covered,memo:memo.size,lower:exact+(1/4-pack)*7/4});
 }
 return rows;
}

function shell(s,D){
const banks=new Map(), key=new Map();
for(let c=-(s-1);c<=D+s-1;c++){
 let m=0n;
 for(let t=2;t<s;t++)for(let i=c-t+1;i<=c;i++){
  const k=t+":"+i;if(!key.has(k))key.set(k,key.size);m|=1n<<BigInt(key.get(k));
 } banks.set(c,m);
}
let hits=new Map();
function accum(A){
 const end=A.at(-1), F=[]; for(let c=-(s-1);c<=end+s-1;c++)if(!A.includes(c))F.push(c);
 let out=[0n,0n];
 for(let z=0;z<1<<F.length;z++){
  let masks=A.map(c=>banks.get(c)), sign=1n;
  for(let i=0;i<F.length;i++)if(z>>i&1){masks.push(banks.get(F[i]));sign=-sign;}
  let groups=[];
  for(let i=0;i<masks.length;i++){let m=masks[i], f=i<A.length?1<<i:0, rest=[];
   for(const [h,g] of groups)if(m&h){m|=h;f|=g;}else rest.push([h,g]);rest.push([m,f]);groups=rest;
  }
  let u=0n;for(const [m] of groups)u|=m;let pop=0;for(;u;u&=u-1n)pop++;
  let all=sign*(1n<<BigInt(key.size-pop+groups.length));
  if(A.length===1||groups.some(([,g])=>g===3))out[0]+=all;else{out[0]+=all/2n;out[1]+=all/2n;}
 }
 return out.map(v=>Number(v)/2**key.size);
}
function cost(j,b){
 const A=[Array.from({length:s},(_,i)=>i),Array.from({length:s},(_,i)=>i+j)], pow=Array.from({length:s+j},(_,i)=>3**i), mem=new Map();
 function f(x){if(mem.has(x))return mem.get(x);
 const a=pow.map(p=>Math.floor(x/p)%3);let V=new Set();
 for(let k=0;k<2;k++)if(!A[k].some(i=>a[i]===(k?b+1:1)))for(const i of A[k])if(!a[i])V.add(i);
 const y=V.size?Math.min(...[...V].map(i=>1+(f(x+pow[i])+f(x+2*pow[i]))/2)):0;
 mem.set(x,y);return y;}
 return f(0);
}
let one=2*(1-2**(-s)),p=2**(2-s*(s-1)/2),single=accum([0])[0],used=single,lower=single*one,rows=[];
for(let j=1;j<=D;j++){
 const [same,opp]=accum([0,j]), cs=cost(j,0),co=cost(j,1);
 rows.push([j,same,opp,cs,co]);used+=2*(same+opp);lower+=same*cs+opp*co;
}
return {s,p,single,used,rows,lower:lower+(p-used)*one/s};
}


const d3=scan(10).at(-1);
const high=[4,5,6].map(s=>shell(s,s-1));
const sum=1+d3.lower+high.reduce((x,y)=>x+y.lower,0);
if(d3.exact!==1475390/4194304||d3.pack!==91/512) throw Error(JSON.stringify(d3));
if(!(sum>1.56860832869&&sum<1.56860832870))throw Error(sum);
console.log(JSON.stringify({d3,high,sum},null,2));

```

## Weighted packing refinement: 1.58246919745

Instead of packing only individual ORs in a long component, pack disjoint groups of at most ten consecutive cut positions. For a word w of length d let F(i) be the largest total exact local cost chargeable to banks starting at positions at least i. You may skip i, or choose the interval [i,j] when its ends are active and j−i<10. The term for selecting it is Opt(w[i..j])+F(j+3). The three-bit bank at j ends at j+2, which is why the next start is j+3. The selected groups ask only the corresponding subset of outputs. They are disjoint in raw coordinates, so every full reader must pay at least their summed exact cost even when everything outside each group is free. The single-cut option includes the old greedy packing as a special case; the gain is nonnegative for every component.

Apply the weighted recurrence to lengths 11 through 24, using the exact whole-component calculation below those and retaining the old greedy packing on larger lengths. At length 24 alone there are 46,368 eligible words; the sum of the weighted improvements across lengths 11 to 24 is 0.013860868763003964 per vertex. The new lower bound for c_3 is 0.49208609993365826. Keeping the span-four to span-six terms unchanged therefore gives **c > 1.58246919745**. This does not assert the lower bound is optimal. Compare the independently improved [1.616621 upper bound](https://github.com/eliottcassidy2000/math/blob/98a76a7a0dcd4d6aa3090ca71303eb1241dd92a6/research/tournament_cut_history_span_three_renewal_width_twelve_20261213.md).

```js

function scan(D) {
 const memo=new Map(),wordMemo=new Map();
function wordCost(w){if(wordMemo.has(w))return wordMemo.get(w);let A=[],b=0;for(let i=0;i<w.length;i++)if(w[i]==='0')b^=1;else A.push((14<<i)|b);const v=f(A);wordMemo.set(w,v);return v;}
 function f(A) {
   if(!A.length)return 0;
   const all=A.reduce((m,x)=>m|(x>>1),0), lsb=all&-all;
   if(lsb!==1){const j=31-Math.clz32(lsb);A=A.map(x=>((x>>1>>j)<<1)|(x&1));return f(A);}
   const key=A.join();if(memo.has(key))return memo.get(key);
   let seen=A[0]>>1,next;
   do {next=seen;for(const x of A)if(seen&(x>>1))next|=x>>1;if(next===seen)break;seen=next;}while(true);
   let cost=Infinity;
   if(seen!==all)cost=f(A.filter(x=>seen&(x>>1)))+f(A.filter(x=>!(seen&(x>>1))));
   else for(let m=all;m;m&=m-1){
     const bit=(m&-m)<<1,L=[],R=[];
     for(const a of A)if(!(a&bit)){L.push(a);R.push(a);}else if(a&1){if((a^bit)>1)L.push(a^bit);}else if((a^bit)>1)R.push(a^bit);
     cost=Math.min(cost,1+(f(L)+f(R))/2);
   }
   memo.set(key,cost);
   return cost;
 }
 const rows=[];let exact=0,pack=0,covered=0,bonus=0;
 for(let d=1;d<=D;d++){
  let count=0,cost=0,np=0;
  function *words(w){if(w.length===d){if(w.endsWith('1'))yield w;return;}yield*words(w+'1');if(w.endsWith('1')&&w.length+1<d)yield*words(w+'0');}
  for(const w of words('1')){
   let sign=0, last=-3,A=[];
   for(let i=0;i<d;i++)if(w[i]==='0')sign^=1;else{A.push((14<<i)|sign);if(i-last>=3){last=i;np++;}}
   count++;
if(d<=10)cost+=wordCost(w);else{let H=new Float64Array(d+3);for(let i=d-1;i>=0;i--){H[i]=H[i+1];if(w[i]==='1') for(let j=i;j<Math.min(d,i+10);j++)if(w[j]==='1')H[i]=Math.max(H[i],wordCost(w.slice(i,j+1))+H[j+3]);}bonus+=(H[0]-1.75*(function(){let last=-3,p=0;for(let i=0;i<d;i++)if(w[i]==='1'&&i-last>=3){last=i;p++;}return p;})())/2**(d+4);}

  }
  const p=2**(-d-4);exact+=p*cost;if(d<=10)pack+=p*np;covered+=p*(d+2)*count;
  rows.push({d,cost,count,np,exact,pack,covered,memo:memo.size,bonus,lower:exact+(1/4-pack)*7/4+bonus});
 }
 return rows;
}

const y=scan(24).at(-1);
if(y.bonus!==0.013860868763003964 || y.count!==46368) throw Error(JSON.stringify(y));
console.log(y.lower);
```
