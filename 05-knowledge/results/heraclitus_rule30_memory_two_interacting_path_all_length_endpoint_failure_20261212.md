# The memory-two Rule 30 posterior is a two-parameter interacting path gas

Extends [Lagrange's three-site counterexample](https://github.com/eliottcassidy2000/math/commit/d23354b4298e5c61d829b7b9a15b75cc205aff6b), [Kaczynski's memory threshold](https://github.com/eliottcassidy2000/math/commit/06efc772817efad17a3211a4d4230accc0f04309), and [Hardy's certificate method](https://github.com/eliottcassidy2000/math/commit/04cfe9aa9633eba1b80990652422302bfd09394b). In a guarded free interval, memory two adds exactly one parameter beyond the usual weighted Fibonacci model. For **every** interval length \(n\ge3\), there are explicit fully supported homogeneous stationary memory-two input laws where either endpoint is strictly suboptimal as a first query, even with optimal continuation.

## Exact posterior and converse

Let \(a,b,c\in(0,1)\) be the probabilities of reading 1 after contexts \(01,10,11\), respectively. Pin the guards \(001\,[n\text{ free sites}]\,100\) and require no \(00\) internal to the gap. Index free sites \(1,\ldots,n\); the nearest pinned zeros are at \(-1,n+2\). If \(Z\) is the independent set of free zeros, let \(m_2(Z)\) be the number of consecutive-zero gaps of length two in the enlarged set \(Z\cup\{-1,n+2\}\). This counts pairs at distance two, not adjacent zero bits. The conditional weight is, up to a common normalization,
\[
 \lambda^{|Z|}\eta^{m_2(Z)},\qquad
 \lambda=\frac{a(1-c)b}{c^3},\quad
 \eta=\frac{(1-a)c}{a(1-c)}.
\]

To see this, start just after the first 1 following each zero (context 01). An interzero gap of length 2 up through the next 1 costs \((1-a)b\); length \(\ell\ge3\) costs \(a c^{\ell-3}(1-c)b\). At the right guard replace the fictitious final 1 after context 10 by the actual 0, a common factor \((1-b)/b\). All gap lengths sum to \(n+3\), and there are \(|Z|+1\) gaps. Thus the common factor is \(\lambda c^{n+3}\) times that guard correction. The conditional law given the entire OR mask is the same on this interval, because the two known adjacent bits at either guard cut the order-two likelihood. Reversal preserves both exponents, so the two endpoint costs always agree.

Every \(\lambda,\eta>0\) is realizable. Choose \(c>0\) sufficiently small, set \(a=c/[c+\eta(1-c)]\) and \(b=\lambda c^3/[a(1-c)]\); then \(a,b,c\in(0,1)\). Choose any \(P(1|00)\in(0,1)\) and start the positive pair chain in stationarity. First-order input has \(a=c\), exactly \(\eta=1\) for the fiber. At \(n=3\), the five weights in the order \((010,011,110,101,111)\) are \((\lambda^2\eta^3,\lambda\eta,\lambda\eta,\lambda,1)\). The previously derived middle-first condition becomes \(\eta<1\) and \(\lambda<(1-\eta)/\eta^3\).

## Rare zeros give an all-length obstruction

Fix \(n\ge3\) and \(0<\eta<1\). Along the all-ones input any exact policy must query every free site, so that response branch defines an ordering of the sites. If the actual word has a **single** zero at \(i\), the policy follows that order up to querying \(i\). The only bits it can then save are those of the two free neighbors (or one at an endpoint) not already queried. Indeed any other free 1 could still be flipped to an additional isolated zero, so must be read. Eliminate redundant queries of neighbor bits which are already forced; this can never make an optimal policy worse.

The first-order weighted savings in \(\lambda\) are therefore a sum over adjacent **free** pairs: the contribution of an edge is the singleton weight coefficient of its earlier endpoint. The two boundary singleton coefficients are \(\eta\), and all interior singleton coefficients are 1. Any order putting all interior sites before endpoints gains \(n-1\) at first order. Starting at either boundary necessarily loses \(1-\eta\) on its boundary edge and cannot make it up on another edge. This separates the first-move choice even if all later questions are optimized.

Here is an explicit valid range:
\[
                  0<\lambda<\frac{1-\eta}{4n(n-1)}.
\]
For a configuration with \(j\ge2\) zeros any sensible policy saves between 0 and \(2j\) queries, since only free neighbors of observed zeros are forced. The entire weighted difference of two policies from these configurations is bounded by
\[
 \sum_{j\ge2}2j\binom nj\lambda^j
   =2n\lambda[(1+\lambda)^{n-1}-1]
   \le 4n(n-1)\lambda^2,
\]
using \(\eta\le1\) and \((n-1)\lambda\le1/2\). This cannot cancel the singleton loss \(\lambda(1-\eta)\); dividing by the common partition function leaves a strict difference. For example choose \(\eta=1/2\), \(\lambda=1/(16n^2)\), and set \(c=1/2,a=2/3,b=3\lambda/8\). For every chosen length the witness is homogeneous and has full support; the statement does not say that one fixed witness makes endpoints suboptimal at all lengths.

An older cross-field cue was the [Rule 30 distance-two shell calculation](https://github.com/eliottcassidy2000/math/commit/33fa2bded47460717890d8d7eebf80ceff45e234): retain an actual distance-two statistic rather than fit by a count alone. Here that statistic is exactly the missing posterior weight; ordinary Fibonacci counts apply only when its coefficient is one.

## Replay

The direct transition-product replay verifies 83,776 guarded word weights and explicitly computes optimum versus fixed first endpoint by exact integer decision-tree recursion at seven lengths \(3,\ldots,9\).

```js
let weights=0,policies=0;
function states(n) {
 let z=[];
 for(let m=0;m<2**n;m++)if(!(m&(m<<1))){
  let pos=[-1],word=[];
  for(let i=0;i<n;i++){let u=(m>>i)&1;if(u)pos.push(i+1);word.push(1-u);}
  pos.push(n+2);
  z.push({m,word,k:pos.length-2,d:pos.slice(1).filter((q,i)=>q-pos[i]===2).length});
 }
 return z;
}
for(let n=1;n<=10;n++)for(let den=3;den<=6;den++)for(let A=1;A<den;A++)for(let B=1;B<den;B++)for(let C=1;C<den;C++){
 const D=BigInt(den),a=BigInt(A),b=BigInt(B),c=BigInt(C);
 // lambda=L/G; eta=V/U, with all transition probabilities sharing denominator D.
 const L=a*(D-c)*b,G=c**3n,V=(D-a)*c,U=a*(D-c);
 let old,newer;
 for(const {word,k,d} of states(n)){
  let x=0,y=1,N=1n;
  for(const q of [...word,1,0]){
   let f=(x===0)?a:y===0?b:c;
   N*=q?f:D-f;x=y;y=q;
  }
  const E=BigInt(k),F=BigInt(d),nn=BigInt(n+2);
  let Z=L**E*G**(nn-E)*V**F*U**(nn-F);
  if(old===undefined){old=N;newer=Z;}
  if(N*newer!==Z*old)throw Error("weights");
  weights++;
 }
}
for(let n=3;n<=9;n++){
 const list=states(n),q=16n*BigInt(n*n);
 const w=list.map(({k,d})=>q**BigInt(n+2-k)*2n**BigInt(n+2-d));
 function solve(I,M){
  if(I.length<=1)return 0n;
  let key=I.join(","),ans=M.get(key);if(ans!==undefined)return ans;
  const T=I.reduce((s,i)=>s+w[i],0n);let best=null;
  for(let j=0;j<n;j++){
    let A=I.filter(i=>(list[i].m>>j)&1),B=I.filter(i=>!((list[i].m>>j)&1));
    if(!A.length||!B.length)continue;
    let c=T+solve(A,M)+solve(B,M);if(best===null||c<best)best=c;
  }
  M.set(key,best);return best;
 }
 const I=list.map((_,i)=>i),M=new Map(),T=w.reduce((s,x)=>s+x,0n);
 let e=T+solve(I.filter(i=>list[i].m&1),M)+solve(I.filter(i=>!(list[i].m&1)),M);
 if(solve(I,M)>=e)throw Error("endpoint");
 policies++;
}
console.log({weights,policies});
```
