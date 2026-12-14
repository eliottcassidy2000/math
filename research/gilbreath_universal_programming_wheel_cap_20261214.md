# Exact cap for programming a Gilbreath parity edge on a finite wheel

**Result.** Let Q be an odd squarefree wheel, d a positive scale, and q=Q/gcd(Q,d). Write J(q) for the maximum gap between consecutive units modulo q, including wrap, and J(1)=1. From any unit seed, choose positive half-gaps divisible by d, keep every site a unit modulo Q, and read the left-edge absolute-difference sequence after division by d and reduction modulo 2 (depth zero is included). **Every infinite binary sequence is attainable if and only if the half-gap cap is at least 2dJ(q).** The same lower bound holds even if the initial unit site may depend on the requested sequence. At scale three the exact caps through wheel primes 7, 11, 13, 17 and 19 are 18, 24, 30, 42 and 54. The cap for existence of some persistent signal can be much lower than the cap for all of them.

## Proof

Let the start be a, a unit. Write the sites as a+d s, where s starts at zero and increases. Primes dividing d never obstruct a site. For the remaining primes the forbidden s is one residue at each prime, so an integer translate of the units modulo q gives exactly the legal s. If the parity of the next increment is prescribed, then the candidate positions lie in one parity class. On that class, write s=2u+e; because q is odd, the legal u again give a translate of the unit wheel. Every run of J(q) consecutive u positions meets it. Taking the first legal candidate gives a strictly positive step of size at most 2J(q) in s, regardless of the requested parity and without knowledge of any later input. This works indefinitely.

Now let g_j be the jth scaled half-gap. Modulo two, absolute difference becomes XOR, so the edge at depth t is
```
b_t = sum_(0<=j<=t) binom(t,j) g_j  mod 2.
```
This is a triangular bijection between infinite binary sequences (its own inverse), so the arbitrary gap parities just constructed program every edge. For the lower bound prescribe an all-zero edge, which forces all scaled gaps even. Along the resulting single parity class, movement is on the translated wheel in u. Every increasing infinite walk crosses a largest wheel gap, even if some legal sites are skipped. One step therefore has scaled size at least 2J(q). For q>1, below that cap all finite all-even runs are uniformly bounded, so the obstruction also excludes eventually nonzero edge sequences with a sufficiently long initial zero run.

This is an exact quantitative application of the [eventual guard distinction](https://github.com/eliottcassidy2000/math/commit/2478f67ac6bb76711c09df5766fe2f96c3d21f9a) and [wheel bottlenecks](https://github.com/eliottcassidy2000/math/blob/9f7cc0c02b52ae440f9221f2bed73ff1e2381f10/research/ramanujan_gilbreath_exact_crt_moat_bridge_cap_20261214.md). The bottleneck there concerns a fixed marked interval; here the demanded parity selects a different translated wheel at each step, and the all-zero edge supplies the universal obstruction. The [three-strand Pascal archive](https://github.com/eliottcassidy2000/math/commit/9d6fb3ba03d8db2581d8e8befdeeb510f9f5949c) supplies the older phase-reading perspective; the [factorial odd-core automaton](https://github.com/eliottcassidy2000/math/commit/cb47e3be370e1e18826d663936d5e6b5c6a50bce) suggests retaining the incoming state.

## Finite prefixes, periodicity, and scope

- At scale one, a finite given half-gap prefix fixes exactly the same number of initial edge parity bits. Any compatible extension of those edge bits can be attained at cap 2J(Q) **on the added half-gaps** provided the splice site is a unit. This applies to a genuine prime prefix ending above the wheel primes; earlier occurrences of the wheel primes stay as they were. It programs parity, not actual magnitude, at the original edge.
- At scale d≥3 with the entire input divisible by d, each programmed one forces an actual height of at least d at that depth. A programmed zero need not imply temperature zero or one. No lower bound on the genuine primes or finite-wheel proof of Gilbreath follows.
- Eventually periodic requested bits give eventually periodic gaps under the greedy construction. Indeed the inverse binomial transform over F₂ takes a rational formal generating series B(z) to B(z/(1+z))/(1+z), which is rational. A rational series over a finite field is eventually periodic by its linear recurrence. Once the input parity is periodic, the greedy scan is a deterministic finite transducer on wheel position and phase.
- The same cap calculation for **raw** residues modulo an integer m coprime to q gives mdJ(q): the request selects one congruence sublattice of stride m; a constant zero word forces a largest gap on it. Do not infer an m-ary absolute-difference edge transform: signs disappear modulo 2, not in general modulo m.

## Exact finite zero delay on the 105 wheel

At scale 3, with starting unit site free, the longest zero prefix of the parity edge has length 0 at cap 3; length 3 at caps 6 and 9; length 19 at caps 12 and 15; and is unbounded at cap 18. More generally, at cap H the maximal run of edge zeros from depth zero counts the largest component, in edges, of the translated unit wheel on q obtained by cutting its consecutive-unit gaps above floor(H/(2d)). Greedy traversal of every legal site realizes the count in its component.

```js
function gcd(a,b){return b?gcd(b,a%b):a;}
function gaps(q){const v=[];for(let i=0;i<q;i++)if(gcd(i,q)===1)v.push(i);return v.map((x,i)=>(v[i+1]??(v[0]+q))-x);}
function peak(g){return g.reduce((a,b)=>Math.max(a,b),0);}
function longest(g,k){let j=g.findIndex(v=>v>k);if(j<0)return Infinity;let a=0,m=0;for(let i=1;i<=g.length;i++){a=g[(j+i)%g.length]<=k?a+1:0;m=Math.max(m,a);}return m;}
let Q=3;
for(const [p,cap] of [[5,12],[7,18],[11,24],[13,30],[17,42],[19,54]]){Q*=p;if(6*peak(gaps(Q/3))!==cap)throw Error(p);}
for(const [h,n] of [[3,0],[6,3],[9,3],[12,19],[15,19],[18,Infinity]])if(longest(gaps(35),Math.floor(h/6))!==n)throw Error(h);
// Replay every parity request through 13 bits at a fixed 105-wheel start.
for(let w=0;w<(1<<13);w++){
  const b=Array.from({length:13},(_,i)=>w>>i&1);
  const raw=b.map((_,i)=>b.reduce((a,v,j)=>j<=i&&(j&i)===j?a^v:a,0));
  let x=11, a=[];
  for(let p of raw){
    let k=1;while((k%2)!==p||gcd(x+3*k,105)!==1)k++;
    if(k>6)throw Error('cap');
    x=(x+3*k)%105;a.push(k);
  }
  for(let i=0;i<b.length;i++){
    if((a[0]&1)!==b[i])throw Error('read');
    a=a.slice(1).map((v,j)=>Math.abs(v-a[j]));
  }
}
```
