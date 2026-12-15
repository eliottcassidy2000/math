# The active arcs determine the eventual rounding period and its exact onset

[Fermat's affine-crossing argument](https://github.com/eliottcassidy2000/math/commit/174398004afe0a0d805d0ad5b6ad5bb04929ec7c) makes the two-batch erasure rounding error eventually periodic. Away from flat continuous minima, **only the active lines at the continuous optimizer are needed to compute the period**. The other lines give a closed, exact onset for each residue class. At 110 alternating runs this yields period 21, with the law valid for every D≥32 but not all D≥31.

## Localize to one opening window

Use [Euclid's exact floor envelope](https://github.com/eliottcassidy2000/each-problem/commit/84394a1b27a550246d697ae40ff3196765262bd6). For 2r runs and D=s+1 write its possible total-cost terms as H_j(D,t):
```
t,
rD−(r−1)t,
t+ceil(j/2)·(D−floor(jt/r)), j=1,…,r−1.
```
Replace floors by their real arguments to form the continuous envelope; let x* be its unique minimizing opening ratio. Choose positive M and K, with K a multiple of r, so x*=K/M. Let A_j=H_j(M,K), A=max A_j, and I={j:A_j=A}. At this unique minimum the active continuous lines have both a negative and a positive slope. In the ordinary nonflat regime with h(2h−1)<r<(h+1)(2h+1), the [closed optimizer](https://github.com/eliottcassidy2000/math/blob/cca790efc7236b81f41d4e3169fa02965ab8f482/research/weil_gilbreath_circular_two_batch_coefficient_closed_form.md) permits K=r, M=4h+1.

Write D=Mn+u with 0≤u<M. For t=Kn+v one has the exact identity H_j(D,t)=nA_j+H_j(u,v). Among active lines alone an optimal integer v is in [0,K]. Indeed their continuous maximum strictly increases away from x*u. Outside [0,K], its value exceeds the nearest endpoint value; at each endpoint each floor is exact because K is a multiple of r. Floors only increase the interior cost terms, so no active optimum outside [0,K] can tie. This uses the unique-minimum hypothesis; at a flat optimum one can instead choose a multiple of r inside the continuous minimizing interval once the interval at distance D is long enough.

## Exact period and onset per residue

For 0≤u<M define
```
W(u) = min_{0≤v≤K} max_{i∈I} H_i(u,v),
V(u) = {v in [0,K] attaining W(u)},
b(u) = min_{v∈V(u)} max(0, max_{j∉I} ceil((H_j(u,v)−W(u))/(A−A_j))).
```
Then the true two-batch optimum T(D) obeys
```
T(Mn+u) = nA+W(u)  if and only if  n≥b(u),  for D≥1.
```
The active lines always force the right-hand side as a lower bound. Equality requires an active-optimal v and no inactive line exceeding it. At that v, each inactive line has exactly the displayed crossing time, because A−A_j is a positive integer. Hence taking the smallest crossing maximum gives both directions, including the exact failure criterion at early n. This is a finite O(MKr) calculation, not a least-common-multiple of all crossings and not a guessed threshold from an extrapolated table.

## 110-run example

For r=55, h=5, M=21, K=55, A=115. The only residue with b(u)=2 is u=10. All others have threshold zero or one. The formula therefore holds for every D≥32, and fails at D=31, whose exact cost is 171 rather than the settled residual value 170. Since gcd(115,21)=1, no shorter eventual period with an integer cost increment is possible. The following replay reads all residue thresholds from the general formula:
```js
const r=55,M=21,K=r;
const H=(D,t)=>[t,r*D-(r-1)*t,...Array.from({length:r-1},(_,i)=>t+Math.ceil((i+1)/2)*(D-Math.floor((i+1)*t/r)))];
const B=H(M,K),A=Math.max(...B),I=B.flatMap((c,i)=>c===A?[i]:[]);
const data=Array.from({length:M},(_,u)=>{
 const V=Array.from({length:K+1},(_,v)=>H(u,v));
 const active=z=>Math.max(...I.map(i=>z[i]));
 const w=Math.min(...V.map(active));
 const n=Math.min(...V.filter(z=>active(z)===w)
  .map(z=>Math.max(0,...z.map((c,i)=>B[i]<A?Math.ceil((c-w)/(A-B[i])):0))));
 return [w,n];
});
if(A!==115||String(data[10])!=="55,2"||data.some((x,i)=>i!==10&&x[1]>1))throw Error("onset");
const budget=D=>Math.min(...Array.from({length:r*D+1},(_,t)=>Math.max(...H(D,t))));
if(budget(31)!==171||budget(52)!==285)throw Error("early residue");
console.log({A,data});
```

This models pure erasures of pooled reports only. Archive routes: [periodic collar envelopes](https://github.com/eliottcassidy2000/math/commit/2d90776cdd61a5a79f3bba75715a4a6517f73faf), [the residual quadratic fold chambers](https://github.com/eliottcassidy2000/math/commit/9923c1feacd5ca5807ca818686f9910fa43805e9), and [marked feedback bands](https://github.com/eliottcassidy2000/abstract-structures/commit/d59c877ed06f456f438fada377a122fea3f7cf5f).
