# Irregular packed BSD cuts still alternate at equal charge

**Proved in the packed line model.** Identical order and spacing are not necessary for the [homogeneous alternating-cut theorem](https://github.com/eliottcassidy2000/math/blob/b02f783d45a3abefafe3705e0b5616a98818e6c6/research/erdos-bsd-equally-spaced-packed-cut-alternation-and-first-defect.md). Start with strictly ordered nonoverlapping intervals supporting the low and high packs. Block \(i\) has \(m_i\) low points and its high pack translates them by \(s_i>0\). Assume all products \(m_i s_i\) are equal and the extracted spin fields are zero. Then the two alternating words are the only minimizers. Spacings, point positions, slacks, and point counts can all vary. Equal charge does not imply the fields vanish; that remains a separate hypothesis.

## Named interval coefficients

The [cross-ratio interaction formula](https://github.com/eliottcassidy2000/abstract-structures/blob/ee128a898fadaa0f80711d7a0f7bcf8d6fd66942/abstract-concepts/bsd-packed-anchor-cut-interactions-and-tail-certificate.md) associates to each block the measure
\[
\mu_i=\sum_{x\text{ low in block }i} \mathbf1_{[x,x+s_i]}(z)\,dz.
\]
Its mass is \(m_i s_i\). For \(i<j\) the interaction weight \(W_{ij}\) is \(\int (y-x)^{-2}\,d\mu_i(x)d\mu_j(y)\). For each \(t>0\), put \(a_i(t)=\int e^{tx}\,d\mu_i(x)\), \(b_i(t)=\int e^{-tx}\,d\mu_i(x)\). Disjoint ordered supports and equal masses make \(a_i\) strictly increasing and \(b_i\) strictly decreasing. In the representation \(W_{ij}=\int_0^\infty t\,a_i(t)b_j(t)\,dt\), set \(a_0=b_{n+1}=0\). Define a positive weight for every named interval with \(l<r\) by
\[
\theta_{lr}=\int_0^\infty t\,(a_l-a_{l-1})(b_r-b_{r+1})\,dt.
\]
It telescopes to \(W_{ij}=\sum_{l\le i<j\le r}\theta_{lr}\), with convergence guaranteed by the strict separation. Equivalently each weight is the mixed difference \(W_{lr}-W_{l-1,r}-W_{l,r+1}+W_{l-1,r+1}\), treating the out-of-range weights as zero.

For \(E=\sum_{i<j}W_{ij}\sigma_i\sigma_j\), the interval expansion converts the score into \(\frac12\sum_{l<r}\theta_{lr}(\sum_{i=l}^r\sigma_i)^2\), up to a constant. Alternation minimizes every interval square simultaneously. Any equal-neighbor join at \(i\) adds at least \(2\theta_{i,i+1}\) via its length-two interval. Thus the minimizers are precisely the two phases, and a word with wall set \(D\) pays at least \(2\sum_{i\in D}\theta_{i,i+1}\). This is an irregular line result, not the periodic chord optimization.

One consequence follows by the homogeneous proof's field comparison: if the maximum absolute alternating field sum over an interval is strictly less than \(\min_i\theta_{i,i+1}\), a best alternating phase still minimizes. Indeed each mismatch run can improve the field by at most twice that maximum, and choose the reference phase differing on no more runs than there are walls.

## Unequal-charge failure

Take the three singleton choices \(\{0,10\},\{11,12\},\{13,23\}\). The adjacent cross ratios are \(11/6\), but the outer cross ratio is \(169/69>11/6\). With zero extracted fields, alternating misses the heavier outer edge; a cut leaving one adjacent edge uncut wins. This isolates the equal-charge condition from mere geometric separation. The distinction between a named wall and its total count continues the [archived tournament interaction read](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/tournament-clock-hidden-mass-mixed-jet-order.md). The only global structure here is positive interval coefficients in the ordinary all-prime geometry, not the Chapter 15 mixed-family or endpoint comparison.

## Replay

280 exhaustive irregular equal-charge boards, plus the unequal-charge counterexample. Compare exact rational products, not rounded logarithms.

```js
function check(blocks,altWins){
 const n=blocks.length, E=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let a=1n,b=1n;const [X,s]=blocks[i],[Y,t]=blocks[j];
  for(let x of X)for(let y of Y){const d=BigInt(y-x);
   a*=d*(d+BigInt(t-s));b*=(d-BigInt(s))*(d+BigInt(t));
  }E.push([i,j,a,b]);
 }
 const alt=Array.from({length:n},(_,i)=>i%2).reduce((a,b,i)=>a+(b<<i),0);
 const score=k=>E.reduce(([a,b],[i,j,x,y])=>((k>>i)^(k>>j))&1?[a*y,b*x]:[a*x,b*y],[1n,1n]);
 const [u,v]=score(alt); let best=0,better=0;
 for(let k=0;k<2**n;k++){const [a,b]=score(k);if(a*v===b*u)best++;if(a*v<b*u)better++}
 if(altWins?(best!==2||better!==0):better===0)throw Error('alternation');
}
let ncheck=0,seed=813; const rand=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%m;
for(let n=3;n<=9;n++)for(let rep=0;rep<40;rep++){
 let x=0,B=[];
 for(let i=0;i<n;i++){
  const m=[1,2,3,4,6][rand(5)],s=12/m,Z=[];
  for(let j=0;j<m;j++){Z.push(x);x+=1+rand(4)}
  x+=s+rand(7);B.push([Z,s]);
 }
 check(B,true);ncheck++;
}
check([[[0],10],[[11],1],[[13],10]],false);
console.log(ncheck);
```
