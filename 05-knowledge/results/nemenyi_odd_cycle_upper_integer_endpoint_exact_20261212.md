# The upper integer endpoint for marked odd-cycle blow-ups

**Theorem.** Let \(m\ge5\) be odd, \(N=mq+r\), \((m+1)/2\le r<m\), and put \(k=r-(m+1)/2\). In the class of graphs with a marked homomorphism to \(C_m\), the maximum edge-bipartization number is \(q(q+1)\). Among its maximizers, the exact largest number of edges missing from the marked complete blow-up is
\[
 (q+1)(2k+1)+\left\lfloor (k-1)^2/4\right\rfloor \qquad(q\ge1).
\]
If \(q=0\), it is \(\lfloor r^2/4\rfloor\). Together with [Lagrange's lower integer endpoint](https://github.com/eliottcassidy2000/math/commit/18361b04c47ae1b523f5574139bd4857829741a7), this gives the endpoint at every integral remainder. This is a marked class result, not unrestricted [Erdős #23](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/23.lean).

## Upper bound: a walk on half-integers

Write \(n_i\) for fiber sizes. A bipartizing cut can leave uncut just the edges across any one base edge, so every adjacent pair must have at least \(q(q+1)\) actual edges at the endpoint. The known maximum for the deletion number also follows from this observation: some adjacent size sum is at most \(2q+1\), hence its product is at most \(q(q+1)\).

For \(q\ge1\), write \(d_i=n_i-q\), \(y_i=d_i-1/2\), and \(e=2k+1\). Each slack \(s_i=d_i+d_{i+1}-1=y_i+y_{i+1}\) is a nonnegative integer, since a size sum at most \(2q\) would give product at most \(q^2\). The slacks sum to \(e<m\). Cut at a zero-slack edge: its two sizes are \(q,q+1\) in some order (the only integers attaining the product threshold at sum \(2q+1\)). The alternating path \(z_i=(-1)^iy_i\), \(0\le i<m\) from one cut endpoint to the other, has endpoints \(\pm1/2\) of opposite signs and total variation \(e\), as \(|z_{i+1}-z_i|=s_i\) on path edges.

Let \(C\) be the number of sign changes on the path, necessarily odd. Put \(h_i=|z_i|-1/2\), nonnegative integers. In each constant-sign run take the peak of \(h\), and let \(S\) be the sum of the run peaks. Each sign change contributes a unit of variation plus the two incident heights, and same-sign edges contribute the absolute height difference. Equivalently, each run is extended with zero heights on both sides for the variation accounting (the endpoint heights already vanish). Thus \(2S\le e-C\).

Expanding the cyclic quadratic gives
\[
 \sum_i d_i d_{i+1}=(e+C)/2+L+Q,
 \quad L=\sum_i(c_i-1)h_i,
\]
where \(c_i\) counts incident sign changes for interior path vertices (endpoint heights vanish), and \(Q\) is the sum of \(h_i h_{i+1}\) on sign-changing path edges minus the corresponding sum on same-sign path edges. Indeed, the cut edge contributes \(-1/4\) in \(\sum y_i y_{i+1}\), each path edge contributes \(-z_i z_{i+1}\), and \(\sum y_i=e/2\). Only singleton sign runs can contribute positively to \(L\), so \(L\le S\). A positive contribution to \(Q\) is bounded by the product of the two adjacent run peaks. Since adjacent path runs have opposite signs and a pair of runs is charged at most once, \(Q\le \lfloor S^2/4\rfloor\).

If \(C\ge3\), then \(S\le k-1\), giving \(\sum d_i d_{i+1}\le e+\lfloor(k-1)^2/4\rfloor\). If \(C=1\), no interior vertex sees two sign changes, so \(L\le0\); the result follows from \(k+1+\lfloor k^2/4\rfloor\le2k+1+\lfloor(k-1)^2/4\rfloor\) (including \(k=0\)). The number of missing edges is at most \(\sum_i[n_i n_{i+1}-q(q+1)]=qe+\sum_i d_i d_{i+1}\).

## Equality: an odd-cycle packing with one compensating shift

Start from alternating low fibers of size \(q\) and high fibers of size \(q+1\), with just one high–high edge. For \(k\ge1\), promote the low fiber immediately next to that high–high edge; this creates a run of four high fibers and three high–high edges. In either core there is still a low fiber, and no consecutive low fibers. Label high slots by \(\mathbb Z/(q+1)\), and low slots by \(1,\ldots,q\).

For each \(a=1,\ldots,q\) and starting high-slot \(b\), make a cycle around the marked fibers: shift the slot by \(a\) across each high–high edge; for each high–low–high passage use low-slot \(a\), and take zero net shift except on one designated passage, where the shift cancels the sum of all high–high shifts. The cycle closes. For fixed \(a\), varying \(b\) exhausts every high slot on every passage; different \(a\)'s use different low slots or different shifts across high–high edges. Hence all \(q(q+1)\) odd cycles are edge-disjoint. Their union has exactly \(q(q+1)\) actual edges per adjacent fiber pair and achieves that deletion number.

For \(k=0\) the unpromoted core omits \(q+1\) edges. For \(k\ge1\) the promoted core initially omits \(3(q+1)\). Split the remaining \(k-1\) vertices as evenly as possible between the middle two fibers in the run of four, leaving all extras isolated. Each extra increases complete capacity by \(2(q+1)\), and the new extras across the central edge add the product \(\lfloor(k-1)^2/4\rfloor\). This gives equality. The compensating high–low–high passage is essential to the construction: an odd number of direct shifts need not sum to zero by itself.

When \(q=0\), every graph in this regime is bipartite by the size-sum bound. The marked completion has at most \(\lfloor r^2/4\rfloor\) edges: when two positive fibers are nonadjacent, the quadratic capacity is linear in how their fixed total mass is split, so one may move all of it to the better fiber. Iterate until positive fibers form a clique, which has size at most two. Use two adjacent balanced fibers and no actual edges to attain equality.

## Replay

The integer-slack scan enumerates 123,615 boards, 121,093 feasible size profiles counting their thresholds, and gives equality for all 112 tested parameter triples. The independent packing replay verifies all 384 core constructions in its range.


```js
let boards=0, feasible=0, matches=0, constructions=0;
for (const m of [5,7,9,11]) for(let k=0;k<=(m-3)/2;k++){
 const e=2*k+1,s=Array(m).fill(0), maxima=Array(9).fill(-1);
 function rec(i,left){
  if(i<m-1){for(let u=0;u<=left;u++){s[i]=u;rec(i+1,left-u);}return;}
  s[i]=left;boards++;
  const d=[(1+s.reduce((a,u,j)=>a+(j%2?-u:u),0))/2];
  for(let j=0;j<m-1;j++)d.push(1+s[j]-d[j]);
  const quad=d.reduce((a,u,j)=>a+u*d[(j+1)%m],0);
  for(let q=1;q<=8;q++)if(d.every((u,j)=>q+u>=0&&(q+u)*(q+d[(j+1)%m])>=q*(q+1))){
   feasible++;maxima[q]=Math.max(maxima[q],q*e+quad);
  }
 }
 rec(0,e);
 for(let q=1;q<=8;q++){
   if(maxima[q] !== (q+1)*e+Math.floor((k-1)**2/4))throw Error('capacity');
   matches++;
 }
}
for (let m=5;m<=35;m+=2) for(let q=1;q<=12;q++)for(let long=0;long<2;long++){
 const mark=Array.from({length:m},(_,i)=>!(i%2));
 if(long) mark[1]=true;
 const highs=mark.map((b,i)=>b?i:-1).filter(i=>i>=0);
 const firstGap=highs.findIndex((v,i)=>(highs[(i+1)%highs.length]-v+m)%m===2);
 const HH=highs.filter((v,i)=>(highs[(i+1)%highs.length]-v+m)%m===1).length;
 const used=new Set();
 for(let a=1;a<=q;a++) for(let b=0;b<=q;b++){
  let now=b,labels=Array(m);
  for(let j=0;j<highs.length;j++){
   let v=highs[j],d=(highs[(j+1)%highs.length]-v+m)%m;
   labels[v]=now;
   if(d===2)labels[(v+1)%m]=a;
   now=(now+(d===1?a:j===firstGap?-HH*a:0)+m*(q+1))%(q+1);
  }
  if(now!==b)throw Error('no closure');
  for(let j=0;j<m;j++){
   const key=[j,labels[j],labels[(j+1)%m]].join(':');
   if(used.has(key))throw Error('edge repeated');used.add(key);
  }
 }
 if(used.size!==m*q*(q+1))throw Error('edge count');
 constructions++;
}
console.log({boards,feasible,matches,constructions});
```
