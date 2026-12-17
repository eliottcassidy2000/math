# Directed adjacent-gap counts miss the first failed Gilbreath step

Even keeping the full directed histogram of adjacent half-gap pairs, and pinning the first two **and** last two half-gaps, does not determine the first depth at which the **local** leading half-gap difference stops being one. This strengthens the earlier [single-pair histogram/cold-word comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cold-prime-gap-word-affine-sieve-weights.md) at the level of exact actual-prime witnesses. It is not the prime-2 anchored conjecture.

Take consecutive-prime windows starting at 4,044,497 and 4,578,437, ending at 4,044,559 and 4,578,499 respectively. Their two ordered half-gap words are
```
 A = (1,2,7,6,2,4,6,3)
 B = (1,2,4,6,2,7,6,3).
```
Their directed bigram multiset is identical: both follow 1→2 and exit at 6→3. the common seven arrows are 1→2, 2→7, 7→6, 6→2, 2→4, 4→6, 6→3, each once. The first two and last two terms are (1,2) and (6,3); the full span is 62 in each case. But the leading sequences under successive absolute differences, including the input value at depth zero, are
```
 A: 1,1,4,0,1,1,0,1
 B: 1,1,1,1,1,0,1,1 .
```
So the first failures are at depths 2 and 5. A second pair of windows starts at 728,867 and 4,298,417 and has first failures at depths 3 and 4 with the same pinned-end and directed-bigram promises. The two first-failure pairs are found by the exact sieve replay below. Up to prime 4,999,999 (equivalently search with upper bound five million), none occurs with five, six or seven half-gaps; with four or fewer the pinned ends determine the entire word. No assertion of global minimality beyond the finite upper bound is made. Each tuple denotes consecutive primes, not a wheel-admissible synthetic tape.

The first witness presents the ambiguity as a permutation of directed trails with the same entry and exit marks: a weighted local inventory keeps the arrows but not the route that modulo and absolute-value folds act on. This echoes the [named Witt meet](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/finite-witt-meet-named-branch-compression.md), where the correct shared mark is part of the intersection; the [marked ordered fold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/absolute-difference-seam-direction-versus-binary-erasure.md), where keeping counts loses the orientation history; and [the orbit join census](https://github.com/eliottcassidy2000/math/blob/579adf7831961c72850b4ac77a6e62d8ba79b0d7/research/collatz-repeated-110-fresh-join-ternary-coverage.md), where a join inherits one specific source address.

```js
function scan(N,w,maxDepth=99){
const composite=new Uint8Array(N+1);
for(let p=2;p*p<=N;p++)if(!composite[p])for(let q=p*p;q<=N;q+=p)composite[q]=1;
const P=[];for(let p=3;p<=N;p+=2)if(!composite[p])P.push(p);
const G=P.slice(1).map((p,i)=>(p-P[i])/2);
const out=[],firstByDepth=new Map();let count=0,classes=0;
function head(a){let v=a.slice(),H=[];for(let n=v.length;n;--n){H.push(v[0]);for(let i=0;i+1<n;i++)v[i]=Math.abs(v[i]-v[i+1]);}return H;}
const cache=new Map();
for(let i=0;i+w<=G.length;i++)if(G[i]===1){
 const v=G.slice(i,i+w), pairs=v.slice(1).map((y,j)=>v[j]+":"+y).sort(),key=[v[0],v[1],v.at(-2),v.at(-1),...pairs].join(",");
 const H=head(v);let d=H.findIndex(x=>x!==1);if(d<0)d=w; if(d>maxDepth)continue;
 if(!cache.has(key)){cache.set(key,new Map());classes++;}
 const map=cache.get(key);for(const [e,j] of map)if(e!==d){count++;const tag=[Math.min(e,d),Math.max(e,d)].join(",");if(!firstByDepth.has(tag)){const t=[P[j],P[i],G.slice(j,j+w),v,head(G.slice(j,j+w)),H];firstByDepth.set(tag,t);out.push([tag,...t]);}}
 if(!map.has(d))map.set(d,i);
}return {N,w,classes,count,out:out.sort((a,b)=>Number(b[0].split(",")[0])-Number(a[0].split(",")[0])).slice(0,10)};
}
for(let w=5;w<=7;w++)if(scan(5000000,w).count)throw Error("short alias");
const x=scan(5000000,8);
const expected=[
 ["3,4",728867,4298417,[1,2,4,5,4,6,5,3],[1,2,4,6,5,4,5,3],[1,1,1,0,1,1,0,0],[1,1,1,1,0,0,1,0]],
 ["2,5",4044497,4578437,[1,2,7,6,2,4,6,3],[1,2,4,6,2,7,6,3],[1,1,4,0,1,1,0,1],[1,1,1,1,1,0,1,1]]
];
if(x.count!==2||x.classes!==32145||JSON.stringify(x.out)!==JSON.stringify(expected))throw Error("audit");
```
