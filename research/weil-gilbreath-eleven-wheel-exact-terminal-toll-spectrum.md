# Exact quotient tolls of the eleven-wheel on a Mersenne terminal band

The [fifteen-wheel potential](https://github.com/eliottcassidy2000/each-problem/blob/2e52a07e74ece44f67c7c436ca86e615ff5ed6de/gilbreath/mersenne-two-unit-terminal-band-fifteen-wheel.md) and [strict slack on the 1155 refinement](https://github.com/eliottcassidy2000/math/blob/b0bcb0f8bdb96c4501c7d2410db3ccb23ceea929/research/gilbreath-terminal-band-eleven-wheel-strict-slack.md) give lower bounds for a true-prime block. Here we optimize the quotient toll on the refined wheel itself, certifying both potentials and matching wheel cycles in all 60 phases.

For any actual consecutive-prime block starting above 11 with L half-gaps 1+Mt_j, M=2^k and t_j nonnegative integers,

    31 sum(t_j) >= 32 L - 298.

Thus the span is at least 2L + 2M max(0, ceil((32L−298)/31)). The uniform coefficient 32/31 cannot be improved using this residue graph alone. It is reached at k≡6 mod 60 on a 155-edge wheel cycle of total quotient 160. For example the phase k≡7 has minimum mean 3, substantially larger than the coarser wheel. These are necessary inequalities on actual primes, not the assertion that the optimizing walks can occur as consecutive prime runs.

## Phase-specific exact slopes

The states are units modulo W=1155. For u→v the least possible quotient c is the unique residue in [0,W−1] with v≡u+2(1+Mc) modulo W. Each actual t_j is at least c. A potential h with q c ≥ p+h(v)−h(u) proves the lower bound q sum(t_j) ≥ pL−range(h). Any directed cycle of equality edges proves that p/q is the minimum possible wheel mean; it can be repeated in this state model, not assumed to be a prime band. The slopes for increasing k mod 60 are:

```
 0–9: 45/32  141/103  236/211  4/3  2/1  16/13  32/31  3/1  3/2  41/29
10–19: 71/61  4/3  7/5  118/79  2/1  4/3  244/191  29/17  48/43  71/47
20–29: 3/2  4/3  67/62  69/53  2/1  62/51  127/122  4/3  3/2  31/23
30–39: 118/113  4/3  3/2  26/23  2/1  197/164  26/19  79/52  3/2  4/3
40–49: 94/71  16/13  34/29  5/4  2/1  72/61  31/29  41/32  3/2  37/31
50–59: 17/16  4/3  251/184  16/13  2/1  172/139  3/2  31/25  247/227  31/23
```

The table was found by min-plus cost iteration. The independent verifier below needs no theorem about that optimizer: it takes the proposed quotients as inputs, constructs potentials using edges of cost at most 12, then verifies the resulting certificates on **every** edge, including all expensive ones. It also searches for a cycle of equality edges in every phase. The uniform certificate verifies the same inequality at the single fraction 32/31 and reports the maximum potential range 298. Using separate phase potentials can be much stronger than the uniform bound.

This sharpens the span of a band **if it occurs**. It does not prove the residue strip cannot be this long, bound general prime gaps, or establish uniform parity or odd-prime divisibility run bounds for Gilbreath.

## JavaScript replay

```js
function certify(entries,fixed=false){
const W=1155,gcd=(a,b)=>b?gcd(b,a%b):a, A=Array.from({length:W},(_,i)=>i).filter(x=>gcd(x,W)===1), n=A.length, I=new Int32Array(W).fill(-1);A.forEach((a,i)=>I[a]=i);
let m=1;
return entries.map(([p,q],k)=>{
 const h=new Int32Array(n), E=[];
 for(let u=0;u<n;u++)for(let c=0;c<=12;c++){const v=I[(A[u]+2*(1+m*c))%W];if(v>=0)E.push([u,v,c]);}
 for(let j=1;j<n;j++){
  let change=false;
  for(const [u,v,c] of E){const z=h[u]+q*c-p;if(z<h[v]){h[v]=z;change=true;}}
  if(!change)break;
 }
 const inv=Array.from({length:W},(_,i)=>i).find(i=>2*m*i%W===1);
 const out=A.map(()=>[]);
 for(let u=0;u<n;u++)for(let v=0;v<n;v++){
  const c=((A[v]-A[u]-2)*inv%W+W)%W, z=q*c-p+h[u]-h[v];
  if(z<0)throw Error("negative edge "+[k,u,v,c,z]);if(z===0)out[u].push(v);
 }
 const active=new Int8Array(n), stack=[], cycle=[];
 function dfs(u){
  active[u]=1;stack.push(u);
  for(const v of out[u]) {
    if(active[v]===1){cycle.push(...stack.slice(stack.lastIndexOf(v)));return true;}
    if(!active[v]&&dfs(v))return true;
  }
  stack.pop();active[u]=2;return false;
 }
 for(let u=0;u<n&&!cycle.length;u++)if(!active[u])dfs(u);
 if(!fixed&&!cycle.length)throw Error("no tight cycle "+k);
 const result={k,m,p,q,range:Math.max(...h)-Math.min(...h),cycle:cycle.map(u=>A[u])};
 m=m*2%W;return result;
});
}
const entries=[[45,32],[141,103],[236,211],[4,3],[2,1],[16,13],[32,31],[3,1],[3,2],[41,29],[71,61],[4,3],[7,5],[118,79],[2,1],[4,3],[244,191],[29,17],[48,43],[71,47],[3,2],[4,3],[67,62],[69,53],[2,1],[62,51],[127,122],[4,3],[3,2],[31,23],[118,113],[4,3],[3,2],[26,23],[2,1],[197,164],[26,19],[79,52],[3,2],[4,3],[94,71],[16,13],[34,29],[5,4],[2,1],[72,61],[31,29],[41,32],[3,2],[37,31],[17,16],[4,3],[251,184],[16,13],[2,1],[172,139],[3,2],[31,25],[247,227],[31,23]];
const all=certify(entries);
const uniform=certify(Array.from({length:60},()=>[32,31]),true);
if(Math.max(...uniform.map(x=>x.range))!==298) throw Error("range");
const critical=all[6];
if(critical.cycle.length!==155||critical.p*critical.cycle.length/critical.q!==160)
  throw Error("sharp cycle");
console.log(all.map(({k,p,q,range,cycle})=>[k,p,q,range,cycle.length]));
```
