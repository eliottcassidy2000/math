# A path of degree-four CRT centers has an exact cooperative locking threshold

**Proved.** In the two-prime private-label incidence model, let k degree-four centers form a path and give each center enough private graph leaves to reach degree four. As usual every graph vertex, including each leaf, also has a private packet. Put \(\theta=\log q/\log p>1\). When \(\theta>1+1/k\), every optimal packet order keeps every expensive residue in one run. When \(1<\theta<1+1/k\), every optimum splits **all k centers** into two runs each, and keeps every cheap edge match. No order splitting a nonempty proper subset of centers can beat a locked optimum at any \(\theta>1\). At equality the locked and fully split states tie for abstract prices (distinct actual primes cannot tie).

The star is k=1, already identified in [Riemann's subcubic cutoff](https://github.com/eliottcassidy2000/math/commit/dd1d2a005758c36a543f0265b71c4be6550dd656). For k growing, the family puts different breakpoints arbitrarily close to equal prices, and the transition requires a simultaneous change at every center. It is a result about this incidence family, not an arbitrary-residue locking criterion.

## Exact optimization

In this construction the original incidence graph is a tree, with \(v=3k+2\) vertices and \(3k+1\) edges. Let F be the chosen cheap matches. Because F is a forest, its components are realizable by linear trails with the minimum visits dictated by their degrees: each degree-three or degree-four center costs one extra visit. This is the acyclic case of the [exact trail visit formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797055183460909). For completeness, pair incident edges locally into visits and leave the unpaired edge at any odd-degree vertex as a trail endpoint. A cycle cannot result in a forest. Arrange matched edges as boundary packets and fill all private and unmatched packets into visits. Thus maximizing \( |F|-\theta\cdot\#\{\text{split centers}\}\) gives the exact saving from the constant price baseline. Any unnecessary extra visit can be removed from an optimum by rebuilding its trail decomposition.

No optimum at \(\theta>1\) has a degree-three center in F. Delete one of its edges: one match is lost and at least one split visit disappears, with no cycle penalty or increase elsewhere. So each split center has degree four, and all its original graph edges are forced. Write S for the set of those centers. All other centers have maximum F-degree two. Exactly \(e_H(S)\) internal path edges are forced, where \(e_H(S)\) counts center-path edges with at least one endpoint in S. Each such edge accounts for two center incidences rather than one. We can attain the maximum \(|F|=2k+2|S|-e_H(S)\): keep the forced internal edges, omit all other internal edges, and bring each nonsplit center up to degree two with its graph leaves. Even an internal center has two such leaves, so this always works.

If \(S=\varnothing\) the score is \(2k\). If S is proper and nonempty, let c be the number of its interval components in the center path. There are \(|S|-c\) internal edges in S and at least c boundary edges to its complement. Therefore \(e_H(S)\ge |S|\) and the score is at most \(2k-(\theta-1)|S|<2k\). If S is the whole path, \(e_H(S)=k-1\), so the score is \(2k+(k+1)-k\theta\). These are the only competing states.

If N is the packet count, this proves the exact optimal logarithmic height
\[
 \big(2(N-2k)-1\big)\log p+(2v-1)\log q
   -2\big[(k+1)\log p-k\log q\big]_+.
\]
In particular, testing local changes or any proper subset of joint splits cannot detect the profitable state below the threshold. For any fixed k, actual legal prime pairs below or above the threshold exist with enough residue labels: take p large enough that \(p^{1/k}>2\) and use a prime between p and 2p for the former case; the latter permits any sufficiently large q. Exact equality would mean \(p^{k+1}=q^k\), which is impossible for distinct primes.

## Exact finite audit

Enumerate all 74,896 edge subsets for k=1 through 5. Check the maximum for each exact set of split centers without degree threes and the overall optimum allowing them, across six test price ratios.

```js

const result=[];
for(let k=1;k<=5;k++){
 const E=[]; for(let i=0;i+1<k;i++)E.push([i,i+1]);
 let last=k;
 for(let i=0;i<k;i++){
  const d=+(i>0)+ +(i+1<k);
  for(let j=d;j<4;j++) E.push([i,last++]);
 }
 const best=Array(k+1).fill(-Infinity);
 const masks=Array(1<<k).fill(-Infinity);
 for(let F=0;F<1<<E.length;F++){
  const d=Array(k).fill(0);let e=0;
  for(let j=0;j<E.length;j++)if((F>>j)&1){
   e++;for(const v of E[j])if(v<k)d[v]++;
  }
  const s=d.filter(x=>x>2).length;best[s]=Math.max(best[s],e);
  if(d.includes(3))continue;
  const S=d.reduce((z,x,i)=>z|((x===4?1:0)<<i),0);
  masks[S]=Math.max(masks[S],e);
 }
 for(let S=0;S<1<<k;S++){
  const s=Array.from({length:k},(_,i)=>(S>>i)&1).reduce((a,b)=>a+b,0);
  const g=E.filter(([i,j])=>j<k&&(((S>>i)&1)||((S>>j)&1))).length;
  if(masks[S]!==2*k+2*s-g)throw Error([k,S,masks[S],g]);
 }
 for(const [p,q] of [[9,10],[4,5],[5,7],[2,3],[1,2],[1,3]]){
  const got=Math.max(...best.map((e,s)=>p*e-q*s));
  const want=2*k*p+Math.max(0,(k+1)*p-k*q);
  if(got!==want)throw Error([k,p,q,got,want]);
 }
 result.push([k,E.length,1<<E.length]);
}
return result;
```
