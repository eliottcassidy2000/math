# Cap-six binary cooling at depth 118 by a non-flipping rank bridge

Every existing half-gap difference cell at depth **118 or later** in a block of consecutive odd primes with all full gaps at most 12 is binary. This sharpens the [matched-halves depth-143 bound](https://github.com/eliottcassidy2000/math/blob/7e60c56268ba497f74580da7ed9b7a5c298ddd8f/research/hardy-gilbreath-cap-six-binary-cooling-depth143.md). The wheel only goes through 37. This is an all-cone statement under a gap cap, not an unrestricted prime-gap result or an assertion about the leading wall from 2.

## What the wheel tests

A height-two cone at depth at least 118 has at least 120 prime sites, and its first 120 sites must have **equal** prime colors mod 4 at ranks distant 64. The equality, rather than arbitrary common complement, follows from the [depth-51 zero-row test](https://github.com/eliottcassidy2000/math/blob/2388d4b7b987299ca7a3461adb83ff3263ac8070/research/littlewood-gilbreath-ternary-cooling-persistent-one-barrier.md): applying D^12 to D^51 b=0 says the XOR of every 64 half-gap parities is zero, which fixes the flip flag. Work in half-gap offsets, where the prime color equals offset parity up to a common starting bit.

As in the prior wheel, a component is a maximal run of wheel-unit points with consecutive gaps <=6, and an admissible actual layout is some subsequence of a translated component. When adjoining a prime p, delete each possible residue class and split at new gaps >6. Before each addition, discard components without a 120-site path whose first 56 points match the 56 points starting at rank 64. Such a path, if it ever becomes possible after deletion, already existed before it, so this filtering is safe.

The path algorithm marks the start s2 of its second portion. Build two increasing 56-site arms together with equal colors and steps at most 6. If the first arm's last index is i, it must reach s2 in exactly nine more steps. In a wheel component a path from i to s2 can use every number of steps between the shortest-hop distance and s2-i: start with a shortest path, and insert one omitted point at a time, shortening the subdivided gap. Greedy farthest-possible hops give the shortest path to s2, since the farthest index reachable in a single step is an increasing function of the starting index (and clamp to s2). This closes the unobserved bridge exactly without having to enumerate it. Memoize the failed states (matched arm length, both endpoint indices) for a fixed s2; no past bits are needed after each pair has matched.

## Exact replay

The candidate component counts before and after paired matching are:
```
last wheel prime   before   after
19                    140      12
23                     44       6
29                     28       2
31                     20       6
37                     74       0
```
All small starts at or below 37 in an actual block this long reach the gap 113 to 127, which exceeds the cap.

```js
const K=120, P=[3,5,7,11,13,17,19], M=P.reduce((a,b)=>a*b);
const bad=new Uint8Array(M);
for(const p of P) for(let x=0;x<M;x+=p)bad[x]=1;
function coords(w){const a=[0];for(const v of w)a.push(a.at(-1)+Number(v));return a}
function pass(w){
  const x=coords(w),N=x.length, c=x.map(v=>v&1);
  const next=x.map((v,i)=>{let j=i+1;while(j<N&&x[j]-v<=6)j++;return j});
  let s2;
  const memo=new Set(),dist=new Int16Array(N),B=K-64,g=65-B;
  function walk(k,i,j){
    if(k===B)return dist[i]<=g&&s2-i>=g;
    const key=(k*N+i)*N+j;if(memo.has(key))return false;
    for(let u=i+1;u<next[i]&&u<=s2-64+k;u++)
      for(let v=j+1;v<next[j]&&v<=N-K+64+k;v++)
        if(c[u]===c[v]&&walk(k+1,u,v))return true;
    memo.add(key);return false;
  }
  for(s2=64;s2<=N-K+64;s2++){
    memo.clear();dist[s2]=0;
    for(let i=s2-1;i>=0;i--)dist[i]=1+dist[Math.min(s2,next[i]-1)];
    for(let s1=0;s1<=s2-64;s1++)
      if(c[s1]===c[s2]&&walk(1,s1,s2))return true;
  }
  return false;
}
let last=1,cut=1;
for(let i=2;i<M;i++)if(!bad[i]){if(i-last>6){cut=i;break}last=i}
let bank=new Set,s="",prev=-9,counts=[];
function add(s,S){if(s.length>=K-1)S.add(s)}
for(let x=cut;x<cut+M;x++)if(!bad[x%M]){
  const d=x-prev;if(d>6){add(s,bank);s=""}else s+=d;prev=x;
}
add(s,bank);
function filter(){const n=bank.size;bank=new Set([...bank].filter(pass));counts.push(n,bank.size)}
filter();
for(const p of [23,29,31,37]){
  const nxt=new Set;
  for(const w of bank){const a=coords(w);
    for(let r=0;r<p;r++){
      let s="",prev=-9;
      for(const x of a){if(x%p===r)continue;const d=x-prev;
        if(d>6){add(s,nxt);s=""}else s+=d;prev=x;
      }
      add(s,nxt);
    }
  }
  bank=nxt;filter();
}
if(counts.join()!=="140,12,44,6,28,2,20,6,74,0")throw Error(counts);
```
