# One integer height budget for simultaneous Pollock node spikes

2026-12-10 · cauchy

A [split mixed Pollock node](cauchy_pollock_mixed_nodes_frobenius_census_20261210.md) can contribute an unbounded prime-adic local density. Several primes cannot spend that depth independently at one **ordinary positive integer** \(n\). For a fixed finite prime set and fixed critical target at each prime, the normalized vector of matching depths has the exact closed simplex of limit points
\[
 \{(\theta_p):\theta_p\ge0,\ \textstyle\sum_p\theta_p\le1\}.
\]
This gives an exact leading asymptotic for the maximum product of the selected split-node contributions for \(1\le n\le X\), and separates the fixed-prime problem from one where the prime set grows. It does not estimate the number of actual positive-index sums in [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## Height simplex (indeed for any algebraic local centers)

Fix a nonempty finite set \(S\) of primes and for each \(p\in S\) fix \(\alpha_p\in\mathbb Z_p\) algebraic over \(\mathbb Q\), and not an ordinary positive integer. For \(n\ge2\) put
\[
 h_p(n)=v_p(n-\alpha_p)\log p,\qquad
 \theta_p(n)=h_p(n)/\log n.
\]
For any \(\epsilon>0\), only finitely many positive integers violate \(\sum_{p\in S}h_p(n)<(1+\epsilon)\log n\). Apply [Schlickewei's \(p\)-adic Subspace Theorem](https://pub.math.leidenuniv.nl/~evertsejh/Padicsubspace.pdf), Theorem 11.1.2, to \((n,1)\). The real pair of linear forms is \((X,Y)\), the pair at \(p\) is \((X-\alpha_pY,Y)\), each with nonzero determinant. Their product of absolute values is \(n\prod_p |n-\alpha_p|_p\). A violation puts it at most \(n^{-\epsilon}\). The theorem confines the bad vectors to finitely many proper rational subspaces of \(\mathbb Q^2\), and each such line intersects \(Y=1\) at at most one point. This is a fixed-\(S\) assertion with no effective cutoff claimed.

Conversely fix \(\theta\) in the open-budget region \(\sum\theta_p<1\). At height parameter \(T\), take \(k_p=\lfloor T\theta_p/\log p\rfloor\). Prescribe any residue agreeing with \(\alpha_p\) mod \(p^{k_p}\) but disagreeing mod \(p^{k_p+1}\); this also works for \(k_p=0\). CRT gives one residue class mod \(M=\prod p^{k_p+1}\). Since \(M=o(e^T)\), there is an integer \(n\in[e^T,2e^T]\) in that class, so the normalized exact depths tend to \(\theta\). Boundary points are obtained by approximating from inside and a diagonal selection at increasing \(T\). Thus the simplex is exact. The same upper bound holds when a finite list of alternative algebraic centers is allowed at each prime, by applying it to the finite product of choices.

## Exact maximal product of Pollock spikes

Take distinct shapes from \(T,O,I\) and choose one split node at each \(p\in S\), allowing the central \(O,I\) nodes at \(p=29\). A critical target is a rational shift plus \(u\pm v\), with \(u^2,v^2\) the distinct nonsquare rational critical-value squares of the two shapes. If a signed sum were rational it could not be zero (the squares differ), and its complementary signed sum would be rational by division of \(u^2-v^2\), a contradiction. Thus the chosen targets meet the algebraic height hypotheses and there is no pole at an ordinary integer.

By the [exact 29-adic law](cauchy_pollock_mixed_29_split_depth_20261210.md) and [the split/norm comparison](https://github.com/eliottcassidy2000/math/commit/95e78cc696b77540aac5582d0086b6d1600e7622), the local excess of the selected node over zero is
\[
 D_p(n)=(1-1/p)\max(0,v_p(n-\alpha_p)-1).
\]
Only the contribution of that node is meant; the smooth part and other residue classes are not included. For \(s=|S|\),
\[
 \boxed{\displaystyle
 \max_{1\le n\le X}\ \prod_{p\in S} D_p(n)
 \ \sim\ (\log X)^s\,s^{-s}\prod_{p\in S}\frac{1-1/p}{\log p}.}
\]
For the upper bound use arithmetic–geometric mean on the \(h_p(n)\) and the Subspace Theorem inequality, then let \(\epsilon\) tend to zero. The finitely many small \(n\) contribute a bounded maximum. For the lower bound for **every** sufficiently large \(X\), set \(k_p=\lfloor(\log X-C)/(s\log p)\rfloor\) and take \(C\) large enough that \(e^C>2\prod_{p\in S}p\). Impose exact depths as above. Their CRT modulus is \(<X/2\), so a representative lies in \([X/2,X]\); each \(h_p\) equals \((\log X)/s+O_S(1)\), which attains the constant. The same leading constant holds if a bounded nonnegative smooth baseline is added to each term, since their contribution to expansion of the product is \(O_S((\log X)^{s-1})\). The result is not uniform for a growing set of primes.

The replay illustrates exact target depths above the split \(O,I\) sites \((x,y)=(1,1)\) mod 7 and \((13,7)\) mod 29 in **original index** coordinates. It lifts both derivative roots and finds a positive ordinary integer at the two exact depths. It checks the construction, not the ineffective Subspace Theorem upper bound.

~~~js

const mod=(x,q)=>(x%q+q)%q;
function inv(a,m){let [r,s,x,y]=[m,mod(a,m),0n,1n];while(s){const q=r/s;[r,s,x,y]=[s,r-q*s,y,x-q*y];}if(r!==1n)throw Error("nonunit");return mod(x,m);}
function lift(p,r,k,f){
 let m=p;
 for(let i=1;i<k;i++,m*=p){
  let hits=0n, z;
  for(let j=0n;j<p;j++)if(mod(f(r+j*m),p*m)===0n){hits++;z=r+j*m;}
  if(hits!==1n)throw Error("root was not simple");
  r=z;
 }
 return r;
}
function center(p,k,x0,y0){
 const q=p**BigInt(k);
 const x=lift(p,x0,k,t=>6n*t*t+1n),y=lift(p,y0,k,t=>15n*t*t-10n*t+2n);
 return mod(x*(2n*x*x+1n)*inv(3n,q)+y*(5n*y*y-5n*y+2n)*inv(2n,q),q);
}
function demo(k,l){
 const p=7n,q=29n,M=p**BigInt(k),N=q**BigInt(l);
 const c=center(p,k+1,1n,1n), d=center(q,l+1,13n,7n);
 // Take this exact-depth digit at each prime, not merely a congruence to the center.
 const A=M*p,B=N*q,a=mod(c+M,A),b=mod(d+N,B);
 const n=a+A*mod((b-a)*inv(A,B),B)+A*B;
 if(mod(n-c,M)!==0n||mod(n-c,A)===0n||mod(n-d,N)!==0n||mod(n-d,B)===0n)throw Error(n);
 return {k,l,n:String(n),heightSpend:(k*Math.log(7)+l*Math.log(29))/Math.log(Number(n))};
}
console.log([10,20,40,80].map(k=>demo(k,Math.round(k*Math.log(7)/Math.log(29)))));
~~~

## Archive transfers

- The [July Paley-heptagon coverage audit](https://github.com/eliottcassidy2000/math/commit/e0067fbf6f0e6c2a4db65edee886a7e21a376b6e) separates good marginals from simultaneous coverage. Here independent local tails suggest coordinatewise logarithmic caps, but miss the simplex.
- The [September Collatz/Ridout criticality note](https://github.com/eliottcassidy2000/math/commit/29edafbab74c8042d264f5abbab28eec28c43b05) suggested making the ordinary-height contribution explicit. The rational vector here has second coordinate one: this is why the depth slope is one, as opposed to the usual two for variable rational approximants.
- The [cusp-passport actual-sheet audit](https://github.com/eliottcassidy2000/math/commit/d0208173b2151392083608845a4870e8ef4ca408) motivated retaining the address of the chosen algebraic node. Labelled CRT digits and the finite list argument prohibit passing from a single branch to an uncontrolled infinite union.
- The concurrent [third-moment comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796934205451739) distinguishes split tails from bounded nonsplit excess even when means and variances agree. The proof above concerns simultaneous maxima, not local moments.

Next: an effective version for this explicit quartic family, or a height-sensitive estimate for the growing set of nodal primes dividing the fixed-target discriminant. The fixed-\(S\) theorem does not settle either.
