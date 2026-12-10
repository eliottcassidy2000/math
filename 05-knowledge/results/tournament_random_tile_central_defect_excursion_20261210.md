# The whole central cut-defect excursion of a random upper tile

2026-12-10. The [unmarked Fibonacci catalog](https://github.com/eliottcassidy2000/math/tree/747aa7b5ba8ccd1f63d55222338071a9c1a8b6a9/05-knowledge/results/tournament_unmarked_rank_completion_fibonacci_profiles_20261210) describes all possible completion profiles. For a random marked upper tile the cut ranks are much more concentrated. Here the entire centered cut-defect profile converges to an explicit two-sided Markov excursion. Its radius has an exact leading tail and a second correction, with different constants for odd and even board sizes. This concerns random marked entries over \(\mathbb F_Q\), not random unmarked tournament isomorphism classes.

## Two outward chains

Let \(R_i\) be the rank of the northeast \(i\times(n-i)\) block of the first iid uniform upper tile, and \(D_i=\min(i,n-i)-R_i\). At a cut with \(m=n-i\) future columns and rank \(r\), removing the next column decreases rank with probability \((Q^r-1)/(Q^m-1)\). Indeed the row span is uniform conditional on the entire previous rank history: invertible changes in the still-future columns preserve that history and act transitively on the subspaces. Dropping the column loses rank exactly when its coordinate axis lies in the span. Then appending the fresh uniform row raises rank with probability \(1-Q^{r'-(m-1)}\), where \(r'\) is the residual rank. This proves the Markov property, not just the one-step marginal formula.

For either parity, in the large-board limit a rightward step after the middle is a time-homogeneous chain \(P\) on the defect \(j\). Zero is absorbing; for \(j\ge1\) the probabilities to \(j,j-1,j-2\) are respectively
\[
 Q^{-2j},\quad (1-Q^{-j})Q^{1-j}+Q^{-j}(1-Q^{-j}),\quad
 (1-Q^{-j})(1-Q^{1-j}).
\]
The last term vanishes at \(j=1\). This follows by letting \(m\to\infty\) in the cut kernel at \(r=m-j\). Moving left away from the middle has the same law by reflection and transpose of the marked board.

Write \(P_k^*=\prod_{\ell=1}^k(1-Q^{-\ell})\), with \(P_0^*=1\) and \(P_\infty^*=\lim_kP_k^*\). On an even board the two sides share a single starting defect \(J\) with limiting law
\[
 \pi_j^{(0)}=\frac{P_\infty^*\, Q^{-j^2}}{(P_j^*)^2}.
\]
Conditionally on \(J\) they are independent outward copies of \(P\). On an odd board the two central cuts have defects \(J_0,J_1\), with \(J_0\) of law
\[
 \pi_j^{(1)}=\frac{P_\infty^*\, Q^{-j(j+1)}}{P_j^*P_{j+1}^*}.
\]
Given \(J_0=j\), the probability of \(J_1=j+1\) is \(Q^{-2(j+1)}\); that of \(J_1=j-1\) is \((1-Q^{-j-1})(1-Q^{-j})\); otherwise it stays \(j\). This is the same deletion and insertion calculation at a rectangular central block of dimensions \(N\) by \(N+1\). Given the pair, the two exterior chains are independent outward copies of \(P\). The initial laws follow from the exact rectangular matrix rank count. Conditional independence is the Markov property just proved.

These statements hold in total variation for the whole centered profile with zeros padded outside the board, separately for each parity. Indeed fixed windows converge by the central rank law and the cut transitions; integer states are tight since the rectangular rank count bounds their tails by a constant times \(Q^{-j^2}\). Off a window of radius \(s\), the union bound for short rectangular nullity is \(O_Q(Q^{-2s})\), uniformly in the board size, using \(\Pr(\mathrm{defect}>0)\le\sum_{\ell>d}Q^{-\ell}\) when the dimension difference is \(d\). The limiting chains satisfy the same tail bound. This describes the whole cut profile, not extra diagonal marks that may enter a completion histogram.

## Sharp tail of the excursion radius

On the limiting profile let \(s\) measure distance to the shared middle cut (even) or to the nearer of the two middle cuts (odd). The event of a nonzero defect at distance at least \(s\) is the union of the two endpoint defect events at distance \(s\), since the defects decrease outward. Set \(x=Q^{-2s}\). As \(s\to\infty\) the probabilities are
\[
\begin{aligned}
 \Pr(\text{radius}\ge s\mid\text{even}) &=
 \frac{2x}{Q-1}
 -\left[\frac{2}{(Q-1)(Q^2-1)}+\frac{Q}{(Q-1)^2}\right]x^2
 +o(x^2),\\
 \Pr(\text{radius}\ge s\mid\text{odd}) &=
 \frac{2x}{Q(Q-1)}
 -\left[\frac{2}{Q^2(Q-1)(Q^2-1)}+\frac{1}{Q(Q-1)^2}\right]x^2
 +o(x^2).
\end{aligned}
\]
For the individual endpoint events use the rectangular full-rank probability \(\prod_{\ell>2s+\epsilon}(1-Q^{-\ell})\), where \(\epsilon=0,1\) is the parity. Expanding its complement to second order gives \(Q^{-\epsilon}x/(Q-1)-Q^{-2\epsilon}x^2/[(Q-1)(Q^2-1)]+O_Q(x^3)\).

For the intersection, let \(f_j(s)\) be the survival probability of the outward chain at step \(s\) starting from \(j\). The function
\(a_j=(Q^j-1)/(Q-1)\) is a nonnegative eigenfunction of \(P\) with eigenvalue \(Q^{-2}\), by the displayed transitions. Since \(a_j\ge1\) at \(j\ge1\), \(f_j(s)\le x a_j\). For each fixed \(j\), \(f_j(s)/x\to a_j\): the finite triangular transition matrix on states \(1,\ldots,j\) has the simple largest eigenvalue \(Q^{-2}\) from state 1 and strictly smaller diagonal entries at all other states. Absorption from 1 gives the normalization \(a_1=1\). Dominated convergence now gives intersection coefficient \(E a_J^2\) in the even case and \(E a_{J_0}a_{J_1}\) in the odd case.

For an iid square matrix, \(E(Q^J-1)^2\to Q\): ordered pairs of nonzero left kernel vectors split into independent pairs with contribution tending to 1 and scalar-proportional pairs (including equality) with contribution tending to \(Q-1\). The same calculation for an \(N\times(N+1)\) block gives \(E(Q^{J_0}-1)\to1/Q\) and \(E(Q^{J_0}-1)^2\to(Q-1)/Q+Q^{-2}\). The odd central transition yields
\[
 E[Q^{J_1}-1\mid J_0=j]= (Q^j-1)/Q+(Q-1)/Q^2.
\]
Thus \(E[(Q^{J_0}-1)(Q^{J_1}-1)]=1/Q\) in the limit. Substitution gives the displayed second terms. In particular the typical finite central disturbance is not just geometrically bounded: its two-side overlap is resolved at the next exponential order.

## Direct finite check

This enumerates the binary upper tiles at orders 4, 5 and 6 and compares every observed sequence probability with the exact deletion/append chain. There are 9, 21 and 51 sequences at those orders.
~~~js
function rank(rows){
 const basis=[];let count=0;
 for(let x of rows)while(x){const j=31-Math.clz32(x);if(basis[j])x^=basis[j];else {basis[j]=x;count++;break;}}
 return count;
}
for(const n of [4,5,6]){
 const es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j]);
 const paths=new Map(),initial=new Map();
 for(let mask=0;mask<2**es.length;mask++){
  const U=Array(n).fill(0);for(let k=0;k<es.length;k++)if(mask>>k&1)U[es[k][0]]|=1<<es[k][1];
  const a=Array.from({length:n+1},(_,i)=>rank(U.slice(0,i).map(x=>x>>i)));
  const key=a.join(",");paths.set(key,(paths.get(key)??0)+1);
 }
 for(const [key,N]of paths){
  const aa=key.split(",").map(Number);let prob=1;
  for(let i=0;i<n;i++){
   const r=aa[i],m=n-i,P=(2**r-1)/(2**m-1),rNext=aa[i+1];let z=0;
   for(let d=0;d<=1;d++){
    const D=d?P:1-P;if(!D)continue;
    const u=r-d,R=1-2**(u-(m-1)),a=rNext-u;
    if(a===0||a===1)z+=D*(a?R:1-R);
   }
   prob*=z;
  }
  if(Math.abs(N-prob*2**es.length)>1e-7)throw Error([n,key,N,prob]);
 }
 console.log(n,paths.size);
}
~~~
