# Exact unrestricted fixed repair of a cyclic fault class under fresh noise

Let t≥2 candidate fault positions form one cyclic series class of the first audit. All pairs of boundary vertices are available for the final batch. Its answers may now suffer e **new** errors and u flagged erasures, independently of the spent first-audit lie. Set d=2e+u+1. The exact fixed repair budget is **ceil(dt/2)**. It is attainable with distinct chords iff d≤t−1, when there is one physical comparison per boundary pair.

By the [cyclic chord criterion and distance interpretation](https://github.com/eliottcassidy2000/math/blob/b1ee101a897a11a1a0837a8b019157f1ffe2953e/research/gilbreath-cyclic-parallel-bank-intersection-steiner-criterion.md), the Hamming distance between the reports of two fault positions equals the number of bank chords crossing the cut between the cyclic interval of boundary vertices separating those positions and its complement. Distance d is necessary and sufficient for the specified errors and erasures. In particular each singleton interval must have degree at least d. Summing gives the lower bound, and also proves the distinct-pair ceiling.

## Distinct bank

Write d=2a or 2a+1. For each stride j=1,...,a, include all cyclic pairs {i,i+j}; each family has t distinct pairs since j<t/2. Each proper nonempty interval has at least two crossing edges in each stride family: its indicator cannot be invariant under a nonzero cyclic shift (there is a unique oriented entrance boundary), and a permutation has equally many crossings into and out of the interval.

For odd d take also a longest-chord edge cover. When t is even this is the antipodal perfect matching. When t is odd the pairs of circular distance floor(t/2) form one odd cycle, and its minimum edge cover has (t+1)/2 edges. These long chords do not duplicate the short strides. The shorter side of any cyclic interval cut has at most floor(t/2) vertices; a longest chord cannot lie wholly within that side. Since every vertex there is covered, at least one long chord crosses. This gives distance d at precisely the degree-bound cost.

## All distances when repeated reports are permitted

For even t repeat the antipodal matching d times. For odd t repeat the full longest-chord cycle floor(d/2) times, and add its edge cover for odd d. The shorter-side argument gives at least two crossings per complete cycle (the two cover edges of any short-side vertex), and one per edge cover. Both constructions use exactly ceil(dt/2) reads. This construction needs only long chords, which are mutually crossing or touching. The distinct construction instead uses short strides to obtain high distance without repeated reports.

As a finite check, the accompanying construction was replayed for every t from 2 to 64 and every 1≤d≤t−1, testing every cyclic interval. This is an unrestricted **repair** benchmark, not a theorem that the required chords occur at literal dyadic separations in an arbitrary physical panel.

```js
(function(){let count=0;for(let t=2;t<=64;t++)for(let d=1;d<t;d++){const E=[];for(let j=1;j<=d/2;j++)for(let i=0;i<t;i++)E.push([i,(i+j)%t]);if(d%2){let h=t>>1;if(t%2===0)for(let i=0;i<h;i++)E.push([i,i+h]);else{for(let i=0;i<t-1;i+=2)E.push([(i*h)%t,((i+1)*h)%t]);E.push([((t-1)*h)%t,0]);}}if(E.length!==Math.ceil(d*t/2)||new Set(E.map(([a,b])=>[Math.min(a,b),Math.max(a,b)].join())).size!==E.length)throw Error("bank");const V=Array.from({length:t},()=>[]);for(const [a,b] of E){V[a].push(b);V[b].push(a)}for(let i=0;i<t;i++){let cross=0;for(let l=1;l<t;l++){let v=(i+l-1)%t;for(let b of V[v])cross+=((b-i+t)%t<l)?-1:1;if(cross<d)throw Error("distance");count++}}}return count;})();
```
