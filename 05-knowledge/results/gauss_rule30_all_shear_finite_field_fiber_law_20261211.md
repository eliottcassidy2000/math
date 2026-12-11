# A nonzero shear excludes Rule 30 walls at every time depth

This follows [Euclid's odd two-sided clock census](https://github.com/eliottcassidy2000/math/blob/baf5cf926d2dfaec348407b3b4fbcf927b513c81/05-knowledge/results/euclid_rule30_odd_two_sided_clock_census_20261211.md) and [the stationary moving-frame wall census](https://github.com/eliottcassidy2000/math/blob/acf078f0bf69d4d792eb942d90df9b78edab2951/05-knowledge/results/gauss_rule30_two_sided_periodic_tapes_and_walls_20261211.md). It is a theorem about sheared fixed tapes, not about the rotation-system genus of the associated graphs or seeded backward clocks.

Over the finite field F_q define
\[
 (Fx)_i=x_i+x_{i-1}+x_{i-2}-x_{i-1}x_{i-2}.
\]
For q=2 this is moving-frame Rule 30. Fix d≥1 and integer s≠0. Impose \((F^d x)_i=x_{i+s}\) at all integer i. Put \(L=\min(-2d,s)\), \(R=\max(0,s)\), \(w=R-L\), \(N=q^w\).

**Theorem.** Every two-sided tape satisfying the equation is spatially periodic, of period at most N. If s<−2d there are exactly N tapes (with an origin, before quotienting by translation). For the other nonzero shears form the spatial successor on the N words of width w, and let B denote the number of words with q predecessors. Then
\[
 B=\begin{cases}
 0 &s<-2d,\\
 q^{w-1-d}(q-1)^{d-1} & s=-2d,\\
 q^{w-1}-q^{w-1-d}(q-1)^d & s>-2d,\ s\ne0.
 \end{cases}
\]
The exact indegree counts are \((q-1)B\) of degree zero, \(N-qB\) of degree one, and B of degree q, with no others. In particular, the N possible registers contain at most \(N-(q-1)B\) periodic tapes. For binary interior or positive shear this upper bound is \(N(1+2^{-d})/2\). The bound is on the first image, not an equality about the later periodic core.

**Proof.** For every d, \(F^d(x)_i=x_i+G(x_{i-2d},\ldots,x_{i-1})\), by induction. If s>0 the rightmost variable in the sheared equation is \(x_{i+s}\), with unit coefficient, and if s<0 it is \(x_i\), also with unit coefficient. Thus each w-word has one successor, by dropping the leftmost digit and appending the unique rightmost digit. In a finite functional graph every bi-infinite path stays on one cycle: at any specified index, sufficiently many earlier vertices force a repeat and hence place that index on a cycle. Conversely every cycle gives tapes, one per state. On the left outside the cone (s<−2d), the leftmost digit also has unit coefficient, and every state lies on a cycle.

For the other cases, fix all the common w−1 digits when comparing potential predecessors. The new digit is affine in the oldest digit \(x_{i-2d}\). There is just one maximal-speed path from that digit to \(F^d(x)_i\). Writing \(Z_j=(F^j x)_{i-2d+2j+1}\) for j=0,…,d−1, the left-edge slope is \(D=\prod_j(1-Z_j)\): at each time the two-step input enters as \(b(1-a)\) and the adjacent one-step input is still outside the first digit's cone. The rightmost initial digit of \(Z_j\) is \(x_{i-2d+2j+1}\), with coefficient one, and these distinct digits lie inside the fixed suffix. Hence under a uniform suffix the \(Z_j\)'s are jointly uniform by triangular elimination. If s>−2d and s≠0, the new digit has slope D or −D and is constant just when D=0, with probability \(1-(1-1/q)^d\). At s=−2d its slope is 1−D, and a uniform product of d independent field elements equals one with probability \((q-1)^{d-1}/q^d\). A collapsed suffix has one q-preimage output and q−1 unhit outputs, while an uncollapsed suffix gives all q outputs. This proves the counts.

**Stationary contrast.** At s=0 the rightmost variable cancels, so the successor argument does not apply. Nevertheless, at odd d there cannot be a nonzero \(F^d\)-fixed tape with an all-zero left tail, for any of these fields. Its first nonzero digit a stays a at all times. The digit immediately to its right increases by a at every step, so \(d a=0\) is necessary. More generally the obstruction holds at every d coprime to the characteristic. This does not exclude a wall between two nonzero background cycles.

A practical corollary: to count satisfying tapes on any spatial ring for s≠0, find the cycle histogram once and sum the lengths of cycles dividing the circumference. The theorem isolates exactly where a wall search, rather than a finite permutation or finite functional core, actually matters.

## Exact replay

The following covers 2,606,631 register transitions in 188 parameter profiles over prime fields 2, 3, 5 and 7. The proof also covers finite extension fields.

```js
let checks=0,profiles=0;
for(const q of [2,3,5,7])for(let d=1;d<=(q===2?7:q===3?4:2);d++)
for(let s=-2*d-3;s<=4;s++)if(s){
 const L=Math.min(-2*d,s),R=Math.max(0,s),w=R-L,N=q**w;
 if(N>270000)continue;
 const H=new Uint32Array(q+1), indeg=new Uint8Array(N), T=new Uint32Array(N), im=new Int16Array(w+1);
 for(let a=0;a<N;a++){
  let z=a;
  for(let i=0;i<w;i++){im[i]=z%q;z=Math.floor(z/q);}im[w]=0;
  for(let j=0;j<d;j++)for(let i=w;i>=0;i--){
   const a=im[i-1]||0,b=im[i-2]||0;
   im[i]=(im[i]+a+b-a*b+q*q)%q;
  }
  const x=s>0?im[-L]:((Math.floor(a/q**(s-L))%q)-im[w]+q)%q;
  T[a]=Math.floor(a/q)+x*q**(w-1);indeg[T[a]]++;checks++;
 }
 for(const j of indeg)H[j]++;
 const size=q**(w-1), c=q**(w-1-d);
 const B=s< -2*d?0:s===-2*d?c*(q-1)**(d-1):size-c*(q-1)**d;
 if(H[0]!==B*(q-1)||H[1]!==N-q*B||H[q]!==B)throw Error([q,d,s,H,B]);
 let Q=new Uint32Array(N),h=0,z=0;for(let a=0;a<N;a++)if(!indeg[a])Q[z++]=a;
 while(h<z){const u=T[Q[h++]];if(!--indeg[u])Q[z++]=u;}
 if(z<B*(q-1)||(s< -2*d&&z))throw Error("pruning");
 profiles++;
}
console.log({checks,profiles});
```
