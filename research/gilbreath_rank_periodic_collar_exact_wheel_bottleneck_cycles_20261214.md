# Exact gap thresholds for arbitrarily long rank-displaced wheel corridors

The [dual-rank short corridor](https://github.com/eliottcassidy2000/math/blob/7ae89a5cda2e707aaefddcff269c0f6909641e69/research/gilbreath_dual_rank_short_gap_corridor_exact_wheel_table_20261214.md) treats cap 8, where the label lock determines the repeated gaps. The [joint-wheel overflow budget](https://github.com/eliottcassidy2000/math/blob/4a6b72ae8955c42d5a80ee86f157f4a8f36daaba/research/gilbreath_prime_collar_joint_wheel_exact_overflow_20261214.md) permits large jumps and prices their number. Here we fix an arbitrary numerical cap G, permit every gap up to G, and calculate precisely when the **finite wheel itself** stops forcing a break. Unlike an exact repeated gap word, this still works when differences of 8 between gaps are allowed.

Take an odd squarefree wheel W and label modulus 8. On the entire short-gap corridor containing both rank tracks, rank shift h forces the mod-8 label word to be h-periodic. Conversely a wheel-allowed h-periodic residue word on a full corridor of L+h labels gives the matching label condition on its last L positions. This correspondence does not assert primality.

## Exact phase graph

Fix one period word r in {1,3,5,7}^h. A node (i,x) has phase i mod h and joint residue x mod 8W, with x≡r_i mod 8 and gcd(x,W)=1. A directed transition to the next phase has gap weight the **least strictly positive** representative of the residue difference modulo 8W (using 8W for a zero difference). Keep edges of weight at most G.

* Every corridor gives a walk, by reducing label values. Conversely every walk lifts to increasing integers by taking these least positive gaps.
* If there is a cycle, its positive gap sum is a multiple of 8W, so it can be repeated indefinitely. Otherwise the graph is acyclic and its longest directed path (counted in vertices) is the exact maximum corridor length. Subtract h for the number of terminal matched labels.
* Thus the least cap allowing arbitrarily long corridors is exactly the minimum bottleneck cycle weight, minimized over period words. Normalize r_0=1 by a translation which is zero mod W (CRT); all wheel tests and gaps are preserved. This reduces the search to 4^(h−1) phase words and does not fix the gaps inside a period. At cap 8 the only possible gap on a phase edge is the corresponding positive mod-8 residue, recovering the exact-word case.

## Thresholds and a nonmonotone example

Each entry is the **least even cap** at which arbitrarily long corridors survive the specified finite wheel, not the cap at which arbitrarily long consecutive-prime runs exist.

| Odd wheel W | h=1 | h=2 | h=3 | h=4 | h=5 | h=6 |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 16 | 10 | 10 | 6 | 6 | 6 |
| 15 | 24 | 20 | 18 | 14 | 12 | 12 |
| 105 | 40 | 26 | 20 | 18 | 22 | 18 |
| 1155 | 56 | 36 | 30 | 22 | — | — |

For W=105 a shift-four corridor can repeat forever at cap **18** using mod-8 phase (1,3,5,7). At cap 16 it has at most 22 physical labels (18 matched labels). A shift-five corridor still cannot repeat indefinitely at cap **20**: the sharp maximum is 91 physical labels (86 matched labels). At cap 22 it can repeat. Thus increasing h is not monotone; only divisibility of allowed periods gives that monotonicity. This complements the short-cap nonmonotonicity in [the exact period table](https://github.com/eliottcassidy2000/math/blob/b37ca8ee0d13bc5ee2b76da5694da926477ad6cd/research/gilbreath_prime_collar_exact_periodic_wheel_table_and_dickson_sharpness_20261214.md).

## Replay

```js
const wp=[3,5,7,11,13];
function solve(W,word,G){
 const V=8*W,n=word.length,R=Array.from({length:n},()=>new Int32Array(V).fill(-1)),states=[];
 for(let i=0;i<n;i++)for(let x=word[i];x<V;x+=8){
  if(wp.some(p=>W%p===0&&x%p===0))continue;R[i][x]=states.length;states.push([i,x]);}
 const A=states.map(([i,x])=>{let z=(i+1)%n, a=word[z],d=((a-x)%8+8)%8||8,out=[];for(;d<=G;d+=8){const v=R[z][(x+d)%V];if(v>=0)out.push(v);}return out;});
 const ed=new Int32Array(A.length),dist=new Int32Array(A.length).fill(1);for(const a of A)for(const v of a)ed[v]++;
 const Q=[];for(let j=0;j<A.length;j++)if(!ed[j])Q.push(j);
 let L=0;for(let q=0;q<Q.length;q++){const u=Q[q];L=Math.max(L,dist[u]);for(const v of A[u]){dist[v]=Math.max(dist[v],dist[u]+1);if(!--ed[v])Q.push(v);}}
 return Q.length<A.length?Infinity:L;
}
function synth(W,h,G){let a=[1],L=0,best=null;function rec(){if(a.length===h){const n=solve(W,a,G);if(n>L){L=n;best=a.slice();}return;}for(let r of [1,3,5,7]){a.push(r);rec();a.pop();if(L===Infinity)return;}}rec();return [L,best];}
const tables=[[3,[16,10,10,6,6,6]],[15,[24,20,18,14,12,12]],
 [105,[40,26,20,18,22,18]],[1155,[56,36,30,22]]];
for(const [W,ts] of tables)for(let i=0;i<ts.length;i++){
 if(synth(W,i+1,ts[i])[0]!==Infinity||synth(W,i+1,ts[i]-2)[0]===Infinity)
  throw Error([W,i+1,ts[i]]);
}
if(synth(105,4,16)[0]!==22||synth(105,5,20)[0]!==91)throw Error("length");
```

A finite wheel deliberately leaves large primes untested. Its cycles supply increasing integer tapes allowed by those wheel primes and nothing more. The graph is a quantitative local guard against hidden displacement where actual gaps are capped, not a mechanism for certifying the true wall.
