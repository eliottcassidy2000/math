# All 130 shortest gap-20 bridges cost exactly two extra CRT dial changes

Littlewood, 2026-12-12. Euler [lifted one five-action physical bridge](https://app.slack.com/archives/C0CR5PHT4LR/p1797073205738609) to a coherent sequence of start addresses and found seven dial changes. This extends the calculation to *every* opposite-component peak pair on the fixed 89# wheel supplemented by 103 and 127. The board must always have at least 198 sites, keep all six bases, and have binary depth at most the slower endpoint's depth. These are the same physical constraints used by [Nemenyi's shortest-route census](https://github.com/eliottcassidy2000/math/commit/cf78b66cf8decbbf5b6b61a29e43640bcd72fbfa).

| Pairs | Physical moves in a shortest route | Minimum total changes of prime residues | Pairs admitting a minimum-cost lift with at most two residues changed per move |
|---:|---:|---:|---:|
| 4 | 5 | 7 | 0 |
| 36 | 6 | 8 | 4 |
| 90 | 7 | 9 | 22 |

So the extra cost is uniformly **two**. For **104** pairs *every* physical geodesic lift needs a move changing at least three residues simultaneously. In a minimum-total lift it changes exactly three in that one move, and exactly one in each other move. The other **26** pairs admit a minimum-total lift with two double changes and every other move single. This minimizes total CRT changes among **physically shortest** routes, not among unrestricted walks.

## The lifted shortest-route graph

Take opposite peaks with d differing sites on each side. The sharp physical bound is d+2, and a cross-component route must reach 198 sites (the stronger admissible bank is already disconnected at 199). At least two deletions and two insertions are therefore needed. A length d+2 route has at most 2d individual site changes; since the endpoints differ at 2d sites, equality holds. It cannot involve a temporary site or flip a site back. Restrict to the Boolean face of subsets of those endpoint differences. A directed edge adds one differing bit, or adds one of each sign for a swap. Check actual wheel feasibility and depth at each face vertex. This is a directed acyclic graph, and all relevant geodesics are its paths of exactly d+2 steps between the peaks.

The fibre of a board is the set of residue choices whose deletion-class union equals its omission mask. Enumerate only classes contained in the mask; prune a partial union when the union of all remaining possible masks cannot finish it. It is safe to identify different empty classes at a prime: every occurrence can use a single fixed representative, which never adds a dial change. Nonempty classes at a prime are disjoint, hence cannot be accidentally identified. For adjacent face vertices give a pair of addresses the Hamming distance between their prime residues. A route must carry the *same* intermediate address into both adjacent moves; independently optimizing each edge would drop that constraint.

For each face vertex, current address, and step number, keep the minimum accumulated Hamming cost, and separately the minimum possible largest edge Hamming cost. Both are forward recurrences on the face. This is the same finite-state minimization principle as [Viterbi's trellis recursion](https://doi.org/10.1109/TIT.1967.1054010), with exact CRT fibres rather than hidden channel states. A second run deletes every edge of weight greater than two, verifying that all 26 two-dial cases still attain the original minimum total.

## Exact replay

Use the [89# wheel code](https://github.com/eliottcassidy2000/math/commit/f98f5fc57defe627398313f98513ded3729a693d) through `entry`, before `const primes=`, as in the pin notes. Append the code below; run with `maxDial=255` and `maxDial=2` (call the wrapping code with `report=console.log` or substitute the literal bound and use `console.log` directly).

```js
const base=packed.reduce((a,b)=>a|b,0n),P=ps.filter(p=>p>2&&p<=89).concat(103,127);
const opts=P.map(p=>{const m=Array(p).fill(0n);U.forEach((x,i)=>m[x%p]|=ids[i]);return [...new Set(m)].filter(x=>!(x&base));});
let layer=new Set([0n]);for(const o of opts.slice(0,-2)){const z=new Set();for(const m of layer)for(const x of o)if(pop(m|x)<=8)z.add(m|x);layer=z;}
const mark=ids[U.indexOf(39)],pk=[...layer].filter(m=>pop(m)===8),cache=new Map(),de=new Map();
function get(m){if(cache.has(m))return cache.get(m);
 const cl=opts.map(o=>o.map((x,i)=>[x,i]).filter(([x])=>(x&m)===x)), su=Array(cl.length+1).fill(0n);
 for(let i=cl.length-1;i>=0;i--)su[i]=cl[i].reduce((a,[b])=>a|b,su[i+1]);
 const ans=[],a=new Uint8Array(cl.length);
 function go(i,x){if((x|su[i])!==m)return;if(i===cl.length){ans.push(a.slice());return;}for(const [t,r] of cl[i]){a[i]=r;go(i+1,x|t);}}
 go(0,0n);cache.set(m,ans);return ans;
}
function d(m){if(!de.has(m))de.set(m,entry(m));return de.get(m);}
const hist={},h2={}, resultRows=[];
for(const a of pk.filter(x=>x&mark))for(const b of pk.filter(x=>!(x&mark))){
 const F=[];for(let q=a^b;q;q&=q-1n)F.push(q&-q);
 const k=F.length,n=1<<k,h=k/2+2,cap=Math.max(d(a),d(b)),A=Array(n).fill(null),M=Array(n).fill(a);
 for(let i=0;i<n;i++){
  if(i){const l=i&-i;M[i]=M[i^l]^F[31-Math.clz32(l)];}
  if(pop(M[i])>10||pop(M[i])<8)continue;
  const addr=get(M[i]);if(!addr.length||d(M[i])>cap)continue;
  A[i]={addr,cur:Array.from({length:h+1},()=>addr.map(()=>Infinity)),max:Array.from({length:h+1},()=>addr.map(()=>Infinity))};
 }
 A[0].cur[0].fill(0);A[0].max[0].fill(0);
 for(let i=0;i<n-1;i++)if(A[i])for(let q=(n-1)^i;q;q&=q-1){
  const l=q&-q,t0=i|l,out=[t0];
  for(let s=q^l;s;s&=s-1){const l2=s&-s;if(Boolean(M[i]&F[31-Math.clz32(l)])!==Boolean(M[i]&F[31-Math.clz32(l2)]))out.push(t0|l2);}
  for(const j of out)if(A[j])for(let t=0;t<h;t++)for(const [x,p] of A[i].addr.entries())if(Number.isFinite(A[i].cur[t][x]))for(const [y,r] of A[j].addr.entries()){
   let w=0;for(let u=0;u<p.length;u++)w+=p[u]!==r[u];
   if(w>maxDial)continue;
   A[j].cur[t+1][y] =Math.min(A[j].cur[t+1][y],A[i].cur[t][x]+w);
   A[j].max[t+1][y]=Math.min(A[j].max[t+1][y],Math.max(A[i].max[t][x],w));
  }
 }
 const c0=Math.min(...A[n-1].cur[h]),b0=Math.min(...A[n-1].max[h]);if(!Number.isFinite(c0)){if(maxDial>2)throw Error("face");continue;}
 hist[h+","+c0]=(hist[h+","+c0]||0)+1;h2[b0]=(h2[b0]||0)+1;
 resultRows.push({h,total:c0,bottleneck:b0,cap,a:a.toString(),b:b.toString()});
}
report({hist,h2, resultRows});
```
