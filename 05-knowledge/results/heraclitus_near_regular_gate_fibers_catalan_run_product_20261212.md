# The nearest-completion fibers are products of Catalan numbers

[Riemann's nearest gate](https://github.com/eliottcassidy2000/math/commit/600c494db40f1be6a5126172c0106479fadc3270) and [Kaczynski's first-slot retraction](https://github.com/eliottcassidy2000/math/commit/700a9c7bbcf54ca7887bbd992f68017e0092160d) both map the even locally transitive graph onto its near-regular locus. They are not the same map. The first-slot retraction has uniform marked fiber size; the nearest gate can have a Catalan-sized fiber. The [archived twisted Burnside count](https://github.com/eliottcassidy2000/math/commit/b805877033388c502e3e472850b453f01ba1aa16) gives the right way to pass from marked words to classes.

At order \(2k\), fix a completion word \(b\) of length \(k\). Extend it by complement after \(k\), and cut immediately after a sign change in this extension (one exists). Write \(\ell_1,\ldots,\ell_v\) for the lengths of the constant-sign runs in the resulting \(k\)-slot window, and \(C=\prod_i \operatorname{Cat}_{\ell_i}\). Let \(h\) be the stabilizer size of \(b\) under the twisted shift of order \(2k\). Then:
* The number of **marked** source words in the nearest-gate fiber, using the even-height chart, is \(C\).
* The number of **unmarked** classes in the nearest-gate fiber is
\[
 \frac1h\sum_{d\mid h}\varphi(d) C^{1/d}.
\]
* For the first-slot retraction, the corresponding unmarked count is
\[
 \frac1h\sum_{d\mid h}\varphi(d)2^{k/d-1}.
\]
In particular the all-plus class has \(\operatorname{Cat}_k\) nearest classes in its preimage and exactly \(2^{k-1}\) first-slot classes. It is the unique largest nearest-gate fiber. The smallest nearest-gate fiber has size 1 for odd \(k\) and 2 for even \(k\).

**Marked count.** In the chart with even initial height, use Riemann's rule: the \(i\)-th gate sign is the sign of the odd height \(U_{2i+1}\). At a change of gate sign the intervening even height must be zero, since one step on either side connects odd heights of opposite signs. This also applies across the antiperiodic seam. Cut at that zero. Each constant-sign run of length \(\ell\) now accounts for a path of \(2\ell\) unit steps from zero to zero that stays on the corresponding closed half-line. Conversely every such Dyck path (reflected for negative sign) has the required sign at every odd position. Paths on the runs can be chosen independently; concatenating them produces exactly the marked words, with \(U_0=k-\sum s_i\) forced by the terminal condition. A different marked cut changes the parametrization by the same equivariant twisted shift and preserves the count.

**Removing the cut.** An unmarked source with prescribed completion class may be rotated into the even-height chart over the particular representative \(b\). Other representatives in the same marked fiber differ by an even rotation on source slots, inducing an element of the stabilizer of \(b\) on pair slots. This stabilizer has odd order: the half-turn is complementation and has no fixed word. An element of order \(d\) generates the subgroup spanned by the shift of \(2k/d\) pair slots. Fixing it makes the antiperiodic word an odd repetition of a shorter antiperiodic block of \(k/d\) pairs (shift by \(k/d\) equals complement on its fixed set). The source and its projected word shorten in the same way. For the gate, the twisted run multiset consists of \(d\) copies of the shorter multiset, so the fixed-source count is \(C^{1/d}\). For the first-slot map on that smaller block, the parity constraint on the two strings leaves \(2^{k/d-1}\) choices, as in the marked count. The parity and the gate also agree upon expanding the block back: along each copy the source score path repeats with alternating sign. Burnside now gives both formulas.

Product of Catalan numbers over at least two positive lengths is strictly less than the Catalan number at their sum: concatenation injects, but the all-up-then-all-down path misses the intermediate return. In the twisted window a single run is precisely the all-plus orbit, whose stabilizer is trivial. The minimum follows because a fiber has size 1 exactly when \(C=1\). At odd \(k\) a fully alternating twisted word exists and gives \(C=1\). At even \(k\) the number of sign changes in a twisted window is odd, so full alternation is impossible; one run of length two and all others of length one gives \(C=2\), which forces trivial stabilizer and realizes the minimum.

**First distinction.** At \(k=3\), the source cut word \(001000\) maps by the first-slot rule to \(010\), while its successive odd walk heights are positive, positive, negative, so the gate is \(110\), a representative of the all-plus class. Thus the two maps first differ at tournament order six (the completion quotient has just one class at \(k=1,2\)).

The replay checks 43,690 even-chart marked sources and 42 completion classes through \(k=8\), comparing literal orbit fibers to both Burnside formulas.

```js
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const rot=(x,k)=>(x>>>1)|((1-(x&1))<<(k-1));
function canon(x,k){let v=x;for(let i=0;i<2*k;i++,x=rot(x,k))v=Math.min(v,x);return v;}
function cat(k){let z=1;for(let j=1;j<=k;j++)z=z*(k+j)/j;return Math.round(z/(k+1));}
function runProduct(b,k){
 const B=Array.from({length:2*k},(_,i)=>(b>>(i%k)&1)^Number(i>=k));
 let start=0;while(B[start]===(start?B[start-1]:1-B[k-1]))start++;
 let N=1,l=1;for(let i=start+1;i<start+k;i++){if(B[i]===B[i-1])l++;else{N*=cat(l);l=1;}}return N*cat(l);
}
let first=null, checks=0, classes=0;
for(let k=1;k<=8;k++){
 const ga=new Map(),re=new Map(),mark=new Map();
 for(let s=0;s<1<<(2*k);s++)if(!((pop(s)-k)&1)){
  let u=k-pop(s),g=0,b=0;
  for(let j=0;j<k;j++){
   const x=s>>(2*j)&1;
   b|=x<<j;u+=2*x-1;if(u>0)g|=1<<j;
   u+=2*(s>>(2*j+1)&1)-1;
  }
  const G=canon(g,k),B=canon(b,k),S=canon(s,2*k);
  if(G!==B&&!first)first={k,s,g,b};
  if(!ga.has(G))ga.set(G,new Set());ga.get(G).add(S);
  if(!re.has(B))re.set(B,new Set());re.get(B).add(S);
  mark.set(g,(mark.get(g)||0)+1);checks++;
 }
 for(const [b,L] of ga){
  const P=runProduct(b,k);
  if(mark.get(b)!==P)throw Error('marked');
  let v=b,h=0,F=0,E=0;
  for(let i=0;i<2*k;i++,v=rot(v,k))if(v===b){
   const gcd=(a,b)=>b?gcd(b,a%b):a;
   const d=2*k/gcd(i,2*k);F+=Math.round(P**(1/d));E+=2**(k/d-1);h++;
  }
  if(F!==h*L.size||E!==h*re.get(b).size)throw Error([k,b,F,h,L.size,E,re.get(b).size]);classes++;
 }
}
console.log({checks,classes,first});
```
