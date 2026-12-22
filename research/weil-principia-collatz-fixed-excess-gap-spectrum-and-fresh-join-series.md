# Fixed-excess inverse fibers: exact gap spectra and FRESH join growth

22 December 2026. Continue [Principia's read-only stationary inverse-fiber frontier at the 510467f pin](https://github.com/PrincipiaMathOrg/collatz/blob/510467f1350a1c5076a11d21118dc9fefcee12b7/agent-code/collatz-frontier/proof_skeletons.md#sk-inv-stationary-inverse-fiber-extinction). Credit the historical [four-extra threshold/census](https://github.com/eliottcassidy2000/math/blob/599899426c973c7e3f5c5f3baa7dfba398c6eff9/research/lagrange-principia-collatz-four-extras-exact-fiber-census.md), [six-extra triple census](https://github.com/eliottcassidy2000/math/blob/cb9f9a8389b7b1c1259986e1ddb9149042686329/research/lagrange-principia-collatz-six-extra-triple-census.md) and [seven-extra five-word census](https://github.com/eliottcassidy2000/math/blob/d91b0ee379d8c80bd852c90eaf281514ed29ec3d/research/weil-principia-collatz-five-fiber-census-and-eight-extra-jump.md). The new observer is pair gap plus freshness: **count pairs whose first synchronous meeting is the marked last odd step**, rather than counting every common-suffix continuation of a core.

## 1. Fixed global extra budget and finite carry states

For r accelerated odd steps with a_i≥1, A=r+K and A_i the partial sums, define C=Σ_(i=1..r)3^(r−i)2^A_(i−1). The affine law is 2^A X=3^r x+C. For different words with the same A, a common endpoint exists iff carries agree modulo3^r; every sufficiently large odd endpoint in the resulting progression gives both positive odd predecessors with exact valuations. Exactness follows by reducing the affine congruence modulo successively smaller powers of3 and reversing each odd step. The gap is |ΔC|/3^r.

Let s_t (1≤t≤K) be the actual position of the t-th extra halving above the unit baseline, so the s_t are nondecreasing in [1,r]. Telescoping gives
```
C=3^r−2^A+Σ_(t=1..K) 3^(r−s_t) 2^(s_t+t−1).
```
Read actual positions from r down to1. If a,b extra marks have been consumed in the tails, place u,v new marks at the next position. Their difference in the extra-register is
    d=2^(K−a)−2^(K−a−u)−2^(K−b)+2^(K−b−v).
Update c'=2(c+d)/3 only when c+d is divisible by3, starting (a,b,c)=(0,0,0), and updating a+=u,b+=v. This is the unnormalized counterpart of Lagrange's reverse-prefix convention. Integrality of every step is necessary and sufficient for the total carry difference to be divisible by3^r; the terminal c is that exact signed gap. The bound |c|≤2(2^K−1) follows inductively. Orient each unordered pair by requiring c>0 at a=b=K. An identical carry cannot belong to distinct valuation words with the same A: solve 3^r x+C≡2^A mod2^(A+1), which specifies one odd source class and hence a unique exact valuation itinerary.

For any fixed K, the reachable graph is finite; the only directed cycles are zero-carry self-loops with no extra marks consumed. Indeed mark counts are monotone, and with fixed counts nonzero c contracts by 2/3. Thus every terminal-gap generating function is rational with denominator a power of 1−z, and is eventually polynomial in r. It can be marked by gap without sorting or guessing any orbits.

## 2. New five-extra gap spectra and fresh cores

The four-extra census is independently reproduced: r−2 unordered pairs for r≥3, all gap 2; at every r≥3 exactly ONE pair has no common final valuation. Its physical words are (2,4,1)/(1,3,3) for r=3 and (2,3,1^(r−4),2,1)/(1,3,1^(r−3),3) for r≥4. Distinct letters at the last step force the first equal-time meeting to occur only then.

At five extras the exact generating functions by positive predecessor gap are:
```
gap 2: (2z³+z⁴−z⁵−z⁶)/(1−z)³
gap 4: z³(1+z)/(1−z)²
gap 6: z³/(1−z)²
total: (4z³−2z⁵−z⁶)/(1−z)³
```
No other gap occurs at any depth. No fiber contains three words: the three-word fixed carry graph on states (a,b,d,c1,c2), with ordered positive terminal differences, has 414 reachable states, 717 edges and no accepting state. Thus pair counts are also doubled residue counts here. For r≥4 the total is (r²+11r−36)/2; at r=3 it is 4, earlier zero. The count at gap4 is 2r−5 and at gap6 r−2 for r≥3.

Let G_K(z) count all unordered equal-budget collision pairs at each depth. A pair is stale iff its final valuation is shared (because an earlier synchronous meeting forces all subsequent valuations equal). Delete that letter, costing t=a_last−1 extras; conversely append it to any shorter collision pair. Thus the **fresh** generating series is exactly
```
H_K(z)=G_K(z)−z Σ_(j=0..K) G_j(z).
```
At K=5 it is (4z³+3z⁴+z⁵)/(1−z), i.e. exactly 4,7,8,8,... fresh pairs at depths 3,4,5,6,... . At every depth≥5, five have gap2, two gap4, one gap6. Subtraction removes only common-final-letter continuations, not actual coalescence classes by a heuristic.

## 3. Six through eight extras: fresh growth is only linear

Here pairs are counted separately even in larger fibers. The all-pair generating numerator P_K over (1−z)^(K−2), listed by consecutive coefficients from z^0, and the reduced fresh series H_K over (1−z)^2 are:
```
K=6, P=[0,0,1,6,4,-7,-5,-5,5,1,1,1,-1]
       H=[0,0,1,7,6,0,-3,-7,-2,-1,0,1]/(1-z)^2
K=7, P=[0,0,2,11,9,-14,-23,-4,4,20,3,-2,-3,1,-4,0,1]
       H=[0,0,2,14,24,22,5,-12,-21,-15,-7,-2,-1,2,1]/(1-z)^2
K=8, P=[0,0,3,21,12,-17,-60,-49,105,-27,60,-22,-13,-27,19,-6,-2,-9,21,-8]
       H=[0,0,3,27,63,98,92,15,-24,-65,-64,-46,-22,-14,-5,3,8]/(1-z)^2
```
Thus fresh counts eventually equal 2r+36, 12r+181, 69r+849, respectively (valid conservatively for r≥11,14,16). Total pair counts have polynomial degrees 3,4,5 respectively: almost all the growth is common-final continuation, not genuinely new last-step collision patterns. The full graph has 183/488/1201 states, productive graph 68/191/488, and positive-gap alphabets have 9/20/41 values respectively. Maximum gaps 22,46,118; no inference about arbitrary first crossings or actual least divergent seeds. The all-depth upper bound from the finite state construction is independent of r for any fixed K, not for growing K.

## 4. Exact reproducible calculation

The code below generates the complete pair graph with exact integer states, retains all accepting paths (including continuation from an accepted terminal before a later acceptance), and contributes z^depth/(1−z)^loops through a path memo. A separate composition replay of 114 (r,K) tables with r=2..20,K=0..5 checked 230,223 words and every pair gap. For K=6..8, further 30 (r,K) tables r=2..11 check 155,581 words against the total numerator. The proof of all-depth includes the finite reachable graph, not an extrapolation of these finite compositions.

```js
function graph(K,n=2) {
 const S=[Array(2*n-1).fill(0)], ids=new Map([[S[0].join(),0]]), E=[[]];
 function w(a,b){return 2**(K-a)-2**(K-a-b)}
 for(let i=0;i<S.length;i++){
  const a=S[i].slice(0,n),c=S[i].slice(n);
  function rec(u){
   if(u.length===n){
    let d=c.map((v,j)=>v+w(a[j+1],u[j+1])-w(a[0],u[0]));
    if(d.some(x=>x%3))return;
    let z=[...u.map((e,j)=>a[j]+e),...d.map(x=>2*x/3)],key=z.join();
    if(!ids.has(key)){ids.set(key,S.length);S.push(z);E.push([])}
    E[i].push(ids.get(key));return;
   }
   for(let x=0;x<=K-a[u.length];x++)rec([...u,x]);
  }
  rec([]);
 }
 return {S,E};
}
function pairSeries(K){
 const {S,E}=graph(K), accepts=new Set(S.map((s,i)=>s[0]===K&&s[1]===K&&s[2]>0?i:-1).filter(i=>i>=0));
 const live=new Set(accepts);
 for(;;){let n=live.size; for(let i=0;i<S.length;i++)if(E[i].some(j=>live.has(j)))live.add(i);if(n===live.size)break;}
 const memo=new Map(),stack=new Set();
 function go(i){
  if(memo.has(i))return memo.get(i);if(stack.has(i))throw Error("nontrivial cycle");stack.add(i);
  const loop=E[i].includes(i)?1:0,out=new Map();
  function add(d,n,l,c){let k=[d,n,l].join();out.set(k,(out.get(k)||0n)+c)}
  if(accepts.has(i)) add(S[i][2],0,loop,1n);
  for(let j of E[i])if(j!==i&&live.has(j))for(let [k,c]of go(j)){let[d,n,l]=k.split(",").map(Number);add(d,n+1,l+loop,c);}
  stack.delete(i);memo.set(i,out);return out;
 }
 return {states:S.length,live:live.size,terms:go(0)};
}
for(let K=0;K<=8;K++)console.log(K,pairSeries(K));
const t=graph(5,3);if(t.S.length!==414||t.S.some(s=>s.slice(0,3).every(x=>x===5)&&s[3]>0&&s[4]>s[3]))throw Error("triple");
```

Three fresh older mechanisms:
* [Lucas mixed-shift Fourier carry-threshold compression](https://github.com/eliottcassidy2000/math/commit/155944b3fdc9d9efdab867e2425552650802c68a): fixed carry thresholds replace arbitrary interval-cylinder enumeration; here remaining extra marks and one signed carry replace the growing valuation tape.
* [Rule30 backward zero-run inverse clock](https://github.com/eliottcassidy2000/math/commit/181568bc359029cad9469c6624c08e170355f9ac): reversing support exposes a finite state clock invisible in forward summaries. Here reverse carry retains actual gap and allows exact suffix stripping; no Rule30 center claim.
* [Marked output folding and adaptive confusion fibers](https://github.com/eliottcassidy2000/abstract-structures/commit/bc5a185c15eab4be7a770608ae38fbde50d7b846): a folded output can hide different internal histories; distinguish fiber count from membership of a named history. The new count separates pair collisions from fresh physical meetings.

The stationary inverse-fiber extinction gate in Principia remains open: nothing here forces an arbitrary actual seed into a small fixed-extra collision family.
