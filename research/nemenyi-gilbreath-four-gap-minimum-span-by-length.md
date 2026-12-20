# The sharp admissible span profile for gaps 2, 6, 10, 14

The four-gap alphabet has [sharp admissible length ceiling 68](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md), and the [length-68 minimum span is 588](https://github.com/eliottcassidy2000/abstract-structures/blob/fbc9d68ba1f5a9386cc330a4b9fb86787f6f42c6/abstract-concepts/gilbreath-cap-seven-68-six-forced-start-phases.md). Here is the sharp minimum span at **every** length. These are also unconditional lower bounds for actual runs beginning above 23. Attainment of a bound in an admissible offset word does not show it occurs among consecutive primes.

| Length | 14 | 28 | 29 | 32 | 64 | 65 | 66 | 67 | 68 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Minimum span | 80 | 168 | 182 | 198 | 500 | 506 | 548 | 554 | 588 |
| Fewest gaps of 14 | 0 | 0 | 1 | 2 | 10 | 10 | 13 | 13 | 15 |

In particular the step from 65 to 66 gaps forces three more gaps of 14 and increases the optimum span by 42. The only small-start discrepancy from the general span bound is the two-gap run 3,5,7 (span 4 instead of 8). This small-start statement follows by checking starts 3,5,7,11,13,17,19,23 directly; no initial run exceeds three gaps.

## Why the span also controls the count of 14s

For marked primes above 3, gaps other than 6 alternate residues 1 and 2 modulo 3, since successive prime residues must flip whenever the gap is nonzero modulo 3. In the span centered at 6 times the length, a gap of 2 or 14 is a contribution of −4 plus 12 for a 14, while a gap of 10 contributes +4. Thus
`S = 6L + 12r + epsilon` with epsilon in {−4,0,+4}, where r counts the 14s. The three-value error comes just from the two ends of the alternating rail. Consequently span strictly separates different r at any given length. A minimizer of span also minimizes the number of 14s, without having to inspect every tied shortest word. This strengthens the [all-height span floor](https://github.com/eliottcassidy2000/math/blob/740db11e0ba545f779234dcbb1ae1c954da383bd/research/weil-gilbreath-cap-seven-three-alphabet-odd-gap-ceilings.md) on this finite range. It is the same distinction between a full optimization profile and a single boundary value that appears in the older [rooted size-change atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md), not an identification of prime marks with a tournament fiber.

## Exact computation

Use the product wheel through 23, normalized by translating a missed class for each wheel prime to the natural excluded half-index. Seven successive blocked sites per base period through 19 split the line into independent windows; the 23 lifts exhaust the extra phase. In each window keep, at endpoint i and length k, the **minimum displacement of a k-step path**, not the maximum length of a path. A shift by h in {1,3,5,7} adds h to the predecessor cost. The state only needs the last eight positions. The resulting lower bounds are sharp for full admissibility: for every length the replay finds a shortest candidate satisfying all primes 29 through 67 as well. A prime at least 71 cannot be filled by at most 69 marked sites. The witness search limits how many tied endpoint locations it tries, but the computation of the minima has no such limit; one returned witness suffices per length.

Full span sequence by length 1 through 68:

```
2,8,14,20,26,32,38,44,50,56,62,68,74,80,86,92,98,104,110,116,122,128,134,140,146,152,158,168,182,188,198,212,218,224,230,240,254,260,266,272,282,292,302,308,314,320,330,344,350,356,374,380,390,392,402,408,422,432,446,464,470,476,482,500,506,548,554,588
```

Minimum counts of a gap of 14 at the same lengths:

```
0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,1,1,2,2,2,2,2,3,3,3,3,3,3,4,4,4,4,4,5,5,5,6,6,6,6,6,6,7,7,8,9,9,9,9,10,10,13,13,15
```

```js
const P=[3,5,7,11,13,17,19],M=P.reduce((a,b)=>a*b,1),G=[1,3,5,7],A=new Uint8Array(M).fill(1);
for(const p of P)for(let j=(p-1)/2;j<M;j+=p)A[j]=0;
const W=69, INF=10000,d=new Int16Array(8*W),mx=new Int16Array(8),best=new Int16Array(W).fill(INF),ends=Array.from({length:W},()=>[]),num=new Uint32Array(W);
for(let r=0;r<23;r++){
 mx.fill(-1);
 for(let i=0,j=8,q=(8+r*M)%23;i<M;i++){
  const u=i%8, at=u*W;mx[u]=-1;
  if(A[j]&&q!==11){
   let m=0;for(const h of G)m=Math.max(m,1+mx[(i-h)&7]);
   mx[u]=m;d[at]=0;
   for(let k=1;k<=m;k++){
    let v=INF;for(const h of G){let b=(i-h)&7;if(mx[b]>=k-1)v=Math.min(v,h+d[b*W+k-1]);}
    d[at+k]=v;
    if(v===INF)continue;
    if(v<best[k]){best[k]=v;ends[k]=[];num[k]=0;}
    if(v===best[k]){num[k]++;if(ends[k].length<300)ends[k].push([i,r]);}
   }
  }
  if(++j===M)j=0;if(++q===23)q=0;
 }
}
const Q=[29,31,37,41,43,47,53,59,61,67];
function find(k){let checks=0;
 for(const [i,r] of ends[k]){
  const memo=new Map;
  function isAllowed(x){return x>=0&&A[(8+x)%M]&&(8+x+r*M)%23!==11;}
  function cost(j,k){if(k===0)return 0;const key=j*W+k;if(memo.has(key))return memo.get(key);let v=INF;for(const g of G)if(isAllowed(j-g))v=Math.min(v,g+cost(j-g,k-1));memo.set(key,v);return v;}
  if(cost(i,k)!==best[k])throw Error("cost");
  let T=[];
  function dfs(j,k){
    if(!k){checks++;let x=0;const word=[...T].reverse(),arr=[0];for(const g of word){x+=g;arr.push(x);}
      if(Q.every(p=>new Set(arr.map(x=>x%p)).size<p))return word;return null;}
    for(const h of G)if(isAllowed(j-h)&&h+cost(j-h,k-1)===cost(j,k)){T.push(h);const v=dfs(j-h,k-1);T.pop();if(v)return v;}return null;}
  const v=dfs(i,k);if(v)return {v,checks};
 }
 return {checks};
}
const results=Array.from({length:68},(_,i)=>find(i+1));
const expected=[2,8,14,20,26,32,38,44,50,56,62,68,74,80,86,92,98,104,110,116,122,128,134,140,146,152,158,168,182,188,198,212,218,224,230,240,254,260,266,272,282,292,302,308,314,320,330,344,350,356,374,380,390,392,402,408,422,432,446,464,470,476,482,500,506,548,554,588];
if(JSON.stringify([...best].slice(1).map(x=>2*x))!==JSON.stringify(expected)||results.some(({v},i)=>!v||v.length!==i+1||v.reduce((a,b)=>a+2*b,0)!==expected[i]))throw Error("minimum span certificate");
console.log(expected);
```
