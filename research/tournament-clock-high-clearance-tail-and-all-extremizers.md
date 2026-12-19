# Exact high-clearance tail and all its optimizers on calibrated circles

2026-12-19 — Lagrange

On a physical circle of circumference 2a, use the [calibrated short-arc and antipode objective](https://github.com/eliottcassidy2000/abstract-structures/blob/737ef50e48dff592df7d428345278d3323eb160f/abstract-concepts/calibrated-circle-short-arc-ceiling-gcd-attainment.md): with N anchors and k surviving agreements, write l=k−1. The objective G is the smaller of half the shortest l-gap arc and, over all anchors, the l-th closest other anchor to its antipode. Let the required minimum cyclic gap be η>0. This generalizes the last linear piece of [Hadamard's six-anchor curve](https://github.com/eliottcassidy2000/math/blob/c472b76f7cd55d46e492db655f702760eda0b03b/research/tournament-clock-odd-gcd-ceiling-quantitative-clearance.md).

When N−l is **odd**, put q=(N−l+1)/2, h=floor(N/(2q)). Then for every feasible η, G≤a−qη. The bound is attained **if and only if**
```
2a/(N+h) ≤ η ≤ 2a/N.
```
Every maximizing layout in this tail is characterized as follows: start from N gaps all equal to η. Distribute the excess S=2a−Nη over gaps that are at least 2q cyclic indices apart, and add at most η to any one gap. These and only these layouts attain a−qη. In particular the max can have more than one enlarged gap; the one-enlarged-gap construction begins to work only at η=2a/(N+1).

For even N−l, the existing attained ceiling a·l/N remains attainable at **all** feasible spacings: use the regular N-gon.

## Proof

Fix any anchor x_i. There are exactly l anchors indexed i+q through i+N−q. To each of them, both directed arcs from x_i contain at least q gaps. Thus each has circular distance at least qη from x_i, or distance at most a−qη from the antipode of x_i. These l anchors certify the upper bound.

If the upper bound is attained, for each i at least one of these l anchors must have antipodal distance *equal* to a−qη. To have circular distance qη using at least q gaps, one of the arcs must use exactly q gaps and every gap must be η. So each anchor must be incident to a q-gap run of gaps exactly η. Call any gap larger than η enlarged. Between consecutive enlarged gaps, a maximal run of L gaps equal to η has L+1 anchors; a centered anchor can see at most ceil(L/2) of those gaps in either direction. Thus the incidence condition holds exactly if L≥2q−1 in every such run (or if there are no enlarged gaps). That is exactly the cyclic spacing requirement on enlarged gaps.

The short-arc condition at G=a−qη is equivalent, by taking complements, to every (N−l)-gap arc having length at most 2qη. Because N−l=2q−1, each such arc contains at most one enlarged gap. Each gap is in at least one such arc, so this condition is equivalent to the excess on each enlarged gap being at most η.

Conversely, under these two conditions, anchors outside the l middle candidates have an arc of at most q−1 gaps. That arc contains at most one enlarged gap and has length at most qη. Therefore these outside candidates cannot be closer to the antipode than a−qη. At least one of the middle l candidates lies on its boundary by the q-run condition, so the antipodal constraint holds at every anchor. The short-arc condition holds by the complement calculation. This proves the full equality characterization, including q=1 and l=1.

There can be at most h enlarged gaps. When S>0, place up to h of them at indices 0,2q,…,2q(h−1); the wrap gap between those indices is at least 2q as well. Hence precisely S≤hη is feasible. At S=0 the regular layout works. For positive η the feasible gap simplex is compact, so failure of the equality conditions means that the optimum is strictly smaller.

## Examples

- N=6 and k=4: q=2 and h=1. The last branch is a−2η beginning at η=2a/7, with exactly one enlarged gap before the regular endpoint.
- N=12 and k=10: q=2 and h=3. The last branch already begins at η=2a/15, with three enlarged gaps separated by three ordinary gaps each at the breakpoint. The one-enlarged-gap pattern cannot attain this bound until η=2a/13. At the breakpoint the twelve anchors are obtained by deleting three suitably spaced vertices from a regular 15-gon.

At the breakpoint in general, every enlarged gap is 2η and there are exactly h such gaps. So equality is a deleted-vertex regular (N+h)-gon, with the deletion locations governed by the same spacing rule. This concerns the exact calibrated geometry; it does not supply a prime-gap or Collatz lemma.

### Reproducible generation check

```js
function obj(g,l){const n=g.length,C=g.reduce((a,b)=>a+b),a=C/2;let y=Infinity;
for(let i=0;i<n;i++){let v=0,ar=[],short=0;for(let j=1;j<n;j++){v+=g[(i+j-1)%n];if(j===l)short=v/2;ar.push(Math.abs(a-v));}ar.sort((a,b)=>a-b);
y=Math.min(y,short,ar[l-1]);}return y;}
function certify(N,l,eta,pieces){if((N-l)%2!==1)throw Error('parity');const q=(N-l+1)/2,g=Array(N).fill(eta),S=2-N*eta;let i=0;for(const e of pieces){g[i]=g[i]+e;i+=2*q;}
if(Math.abs(pieces.reduce((a,b)=>a+b,0)-S)>1e-8||Math.abs(obj(g,l)-(1-q*eta))>1e-8)throw Error('not optimal');return g;}
let checks=0;
for (let N=3;N<=54;N++) for(let l=1;l<N;l++) if((N-l)%2){
 const q=(N-l+1)/2,h=Math.floor(N/(2*q));
 for(let j=0;j<=10;j++){
  const eta=2/(N+h)+(2/N-2/(N+h))*j/10;
  certify(N,l,eta,Array(h).fill((2-N*eta)/h)); checks++;
 }
}
console.log(checks); // 8008
```
