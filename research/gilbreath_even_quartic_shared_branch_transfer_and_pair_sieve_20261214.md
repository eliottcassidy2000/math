# Shared branch points change the even-quartic prime-packet exponent

The [non-even quartic calculation](./gilbreath_quartic_prime_packet_three_larger_sieve_exponents_20261214.md) gives product local densities for fixed translates. A depressed even quartic \(f(x)=x^4+u x^2\) with \(u\ne0\) has a different, exact behavior: its two finite branch points can be shared between translates. The correct local rule is a two-state transfer along paths of shared branch points.

For \(f=x^4+2x^2\) and two packet starts separated by one, the fraction of allowed launch residues is
\[
 \begin{cases}
 11/32+O(p^{-1/2}), &p\equiv1\pmod4,\\
 14/32+O(p^{-1/2}), &p\equiv3\pmod4 .
 \end{cases}
\]
Thus the optimized larger-sieve start bound is **\(O(X^{77/200})\)** for interval width \(X\) up to a fixed small constant times \(N^{200/77}\), with \(N\) consecutive parameters per packet and every label above \(N\). If the two branch sets are disjoint, the corresponding exponent is \(25/64\). The shared case is not predicted by multiplying one-packet densities. This is a prescribed-shift count, not a bound on the longest zero run.

## The overlapping abelian characters

Use output coordinate \(z\) and translates \(f(x)-(z-h_i)\). Write \(v=u^2/4\). The two independent quadratic characters of the \(i\)-th dihedral group are:
- \(S_i\), the sign in its four-root permutation, from the squareclass of \(-(z-h_i)\) (the discriminant is \(-16(z-h_i)(u^2+4(z-h_i))^2\));
- \(B_i\), the swap of the two blocks obtained by solving for \(x^2\), from the squareclass of \(z-h_i+v\).

The geometric group of each cover is \(D_4\) of order eight. It embeds in the group preserving the two blocks; the two squareclasses above are independent geometrically, since they have different finite simple zeros. Any two lifts of independent characters in \(D_4/Z(D_4)\) have nontrivial commutator. This proves the full group without a generic quartic assumption.

The distinct finite branch sites \(h_i,h_i-v\) give independent geometric squareclasses over the algebraically closed constant field, by their simple zeros. Over the finite field one shared site gives the same quadratic bit on both copies, with the sign character also carrying the constant \(\epsilon=\chi_p(-1)\). There are no hidden constraints in the central lifts. To see this, select joint character vectors supported just at \(h_i\), respectively \(h_i-v\), and lift them to the geometric group. Their commutator is the nontrivial center on factor \(i\). On another factor it can be nontrivial only if that factor has the same unordered pair of branch sites, which is impossible at good primes for distinct translates of the same nonzero \(v\). This isolates every central coordinate. Hence each attainable joint character vector has all central lifts, equally weighted over the arithmetic Frobenius coset. Exclude the finite primes where distinct branch sites collide on reduction, where coefficients are not integral, or where the reductions degenerate.

## Compute the transfer

If \(B_i=-1\), both lifts swap the blocks and have no fixed point. If \(B_i=+1,S_i=-1\), neither is a derangement; if both are positive exactly one of the two lifts is a derangement. Each finite branch bit is independent and uniform before applying these weights. The graph with edges \(h_i\to h_i-v\) on the distinct sites is a disjoint union of directed paths, as each vertex has at most one incoming and one outgoing edge and the step is fixed nonzero over \(\mathbf Q\). With states ordered \(+,-\), a path of \(j\) edges contributes \(\tfrac12\mathbf1^T M_\epsilon^j\mathbf1\), with
\[
 M_+=\begin{pmatrix}1/4&1/2\\0&1/2\end{pmatrix},
 \qquad
 M_-=\begin{pmatrix}0&1/2\\1/4&1/2\end{pmatrix}.
\]
Each entry includes the probability \(1/2\) of the next branch bit; the first bit supplies the outer \(1/2\). Components multiply, not individual overlapping edges. A single edge contributes \(5/8\) either way; a two-edge component contributes \(11/32\) or \(14/32\). Fixed-cover [finite-field Chebotarev](https://math.mit.edu/~poonen/papers/derangements.pdf) gives the stated \(O(\sqrt p)\) errors in the counts outside the branch points. The arithmetic coset matters: merely using geometric disjointness of the centers would omit the sign flip at primes \(3\bmod4\).

## Local sieve price

The cutoff \(N\) covers a complete residue cycle in the parameter for every prime \(p\le N\), and labels exceeding \(N\) cannot be the sieving prime itself. For a shared two-edge component the reciprocal local densities average to
\[
 \gamma=\tfrac12(32/11+32/14)=200/77
\]
in the coefficient of \(\log Y\) of the [larger-sieve denominator](https://www.impan.pl/en/publishing-house/acta-arithmetica/all/18/0/97714/a-larger-sieve), using the fixed mod-four prime sum. In fact the mean *density* is still \(25/64\); averaging it before taking the reciprocal gives the wrong exponent. The \(O(\sqrt p)\) errors and finitely many bad primes cost \(O(1)\) in the denominator. Use \(Y\) a sufficiently large constant times \(X^{1/\gamma}\), with \(Y\le N\), to obtain the stated local bound. The method also gives the analogous coefficient for any finite path union from the two matrices.

This uses the atlas's quadratic-prime pair sieve for the counting stage, the phase-splice card for retaining a common phase until gluing, and the low-dimensional output-sieve card for keeping the observed family separate from arbitrary heights. It counts actual prime-valued starts, and thus also bounds consecutive-prime starts, but does not supply a uniform integer-wall estimate.

~~~js
function check(){
const r=[];for(const p of [101,103,1009,1013,1019,10007,10009,100003,100019]){
 const prime=Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q);if(!prime)throw Error(p);
 const hit=new Uint8Array(p);for(let x=0;x<p;x++){const y=x*x%p;hit[y*(y+2)%p]=1;}
 let h=0;for(let t=0;t<p;t++)if(!hit[t]&&!hit[(t+1)%p])h++;
 const n=p%4===1?11:14, err=Math.abs(32*h-n*p)/(32*Math.sqrt(p));if(err>5)throw Error([p,h,err]);r.push([p,h,n,err]);}
return r;}
console.log(check());
~~~
