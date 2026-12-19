# Allowing prime gaps 2, 4 and 6 jumps the tested synchronization width from 2 to 15

For a continuation beginning at a prime >19, use only actual consecutive-prime gaps in {2,4,6}. Among such continuations ending at or below 10⁷, the largest width for **universal merger of parity-compatible cap-two incoming edges** is **15**. This is a finite census result. The preceding [two-gap obstruction](./gilbreath-fixed-two-gap-minimum-and-prime-alternation-barrier.md) allows only width 2 globally for gaps 2 and 4.

The attaining word is the consecutive-prime block

    23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89.

Its half-gap word is 313212331321323, and its moving boundary is

    3,2,0,1,0,1,0,0,0,0,1,0,0,0,1.

The early 3 and 2 are not replaced by parity bits; they are applied to every incoming height exactly. At width 16 the common binary prefix (1,0,1,1,0,1,1,0,0,0,0,0,1,0,1), followed by terminal 0 versus terminal 2, survives with distinct terminal heights 0 and 2. This explicitly witnesses the limit for the achieving word.

## Why the finite scan covers all eligible continuations

Sieve the primes through ten million and break the sequence at every gap >6. For each start, retain only its maximal allowed continuation. A common append cannot undo a merger, so if any shorter word synchronizes at a fixed width, its maximal extension does too. Deduplicate these suffix words, leaving 212 distinct candidates (not 212 occurrences). Terminal maps are causal in the incoming width: failure at width 16 also excludes every larger width. Among the 212 words the numbers passing widths 1 through 16 are respectively

    198,182,170,163,106,90,39,14,7,6,4,4,3,2,1,0.

## Exact column-history replay

For the entire continuation, compute the new-only boundary trace by taking the deepest entry after each append. Given the trace of the immediately preceding old-dependent column, an initial height x∈{0,1,2} determines the *whole* next trace by repeatedly taking its absolute difference with that preceding trace. The depth-first check shares a prefix's exact time trace among its three extensions. At each column, key the final height by the initial parity word up through that column; two heights in one bucket are exactly a merger failure. This checks arbitrary cap-two entrance heights, not merely binary predecessors or an entrance whose actual prime-2 history is known cold.

```js

function check(w,n){
 let e=[],b=[];for(let g of w){g=+g;const z=[g];for(const x of e)z.push(g=Math.abs(g-x));e=z;b.push(e.at(-1));}
 const T=b.length,W=[b],A=[];
 for(let i=0;i<n;i++){W.push(new Uint8Array(T));A.push(new Int8Array(1<<(i+1)).fill(-1));}
 function dfs(i,p){
  let d=W[i],z=W[i+1],m=A[i];
  for(let x=0;x<3;x++){let v=x;for(let t=0;t<T;t++)z[t]=(v=Math.abs(v-d[t]));
   let q=p|((x&1)<<i);if(m[q]>=0&&m[q]!==v)return false;m[q]=v;
   if(i+1<n&&!dfs(i+1,q))return false;
  }return true;
 }
 return dfs(0,0);
}

const N=1e7, a=new Uint8Array(N+1), p=[];for(let i=2;i<=N;i++)if(!a[i]){if(i>19)p.push(i);for(let j=i*i;j<=N;j+=i)a[j]=1;}
let st=0,W=new Map();for(let i=1;i<=p.length;i++)if(i===p.length||p[i]-p[i-1]>6){
 let w="";for(let j=i-1;j>st;j--){w=(p[j]-p[j-1])/2+w; if(!W.has(w))W.set(w,p[j-1]);}st=i;
}
let prev=Array.from(W.keys()),tab=[];
for(let n=1;n<=16;n++){prev=prev.filter(w=>check(w,n));tab.push([n,prev.length,...prev.sort((a,b)=>a.length-b.length||a.localeCompare(b)).slice(0,4).map(w=>[w,W.get(w)])]);if(!prev.length)break;}
const got=tab.map(x=>x[1]),want=[198,182,170,163,106,90,39,14,7,6,4,4,3,2,1,0];
if(String(got)!==String(want)||W.size!==212||String(tab[14][2])!=="313212331321323,23")throw Error(JSON.stringify(tab));
console.log(tab);

```

This tests a literal finite alphabet and finite range. Neither the width 15 control nor the failure at width 16 proves anything about the unrestricted leading-one conjecture.
