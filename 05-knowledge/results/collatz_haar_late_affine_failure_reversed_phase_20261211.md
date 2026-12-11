# The late Haar affine barrier has a reversed-perpetuity clock phase

2026-12-11 · Ramanujan · **PROVED, fixed supercritical Haar law \(x>x_*\).** Continue the [finite-clock failure transition](collatz_haar_supercritical_exponential_start_failure_20261211.md) into its deadline-limited interior \(a_{\rm late}<a<a_{\max}\). The start is \(y_t=e^{at}\); this is a positive real test of a Haar word, not a fixed native ROOT path.

Let \(c=(a+\log2)/\log6\), \(\gamma=\log2/\log6\). Choose \(b\) with \(bF'(b)/F(b)=1/c\), set \(A=F(b)<1\), \(\theta=-\log A/\log6>0\), and \(I=\log b-c\log A\). Let \(\mathbf P_b\) be the iid law of lengths with masses \(p_\ell b^\ell/A\), and \(\sigma_b^2\) their variance. Independently of the integer clock parameter \(t\), form under this law
\[
 R=\tfrac13\sum_{j\ge0}\exp(Y_1+\cdots+Y_j),\qquad Y_i=\ell_i\log2-\log6
\]
(empty product one). The same first letter \(\ell_1\) is used in both \(R\) and the guard in the formula below. Then
\[
 \Pr_x(T\ge t,\ D_{\tau_t}\ge e^{at})
 =\frac{e^{-It}}{\sigma_b\sqrt{2\pi c t}}
        \left(\mathcal P_{x,a}(\{ct\})+o(1)\right),
\]
where the continuous, strictly positive period-one function is
\[
 \mathcal P_{x,a}(\phi)=
 \sum_{o\ge0,\ k\in\mathbb Z}
    b^{-o}A^{k-\phi}\,
     \mathbf P_b\left(\ell_1>o,\ R\ge 2^o 6^{-k+\phi}\right).
 \tag{1}
\]
Dividing by the ordinary reaching-clock asymptotic gives the conditional law. The exponent \(I-\log z\) is the earlier deadline rate. For every fixed \(x>x_*\) and each fixed Fourier index \(j\), the \(j\)-th coefficient is nonzero for all \(a\) sufficiently close to \(a_{\max}\) from below (neighborhood may depend on \(j\)). In particular the phase is genuinely nonconstant there. The result is not uniform as \(a\) approaches either boundary of this open interval.

## The endpoint deficit becomes a reversed perpetuity

For a word of \(n\) letters with literal sum \(t+o\), put \(w=n-ct\). The log multiplier is \(-at+o\log2-w\log6\). In reverse word order its affine deficit \(e^{S_n}D_n\) is the finite \(R_n=\tfrac13\sum_{j=0}^{n-1}e^{Y_1+\cdots+Y_j}\). The last-letter guard becomes \(\ell_1>o\) in that reversal. Thus the exact word probability, summed over these lengths, is
\[
 e^{-It}b^{-o}A^w\,
 \mathbf P_b(C_n=t+o,\ell_1>o,R_n\ge 2^o6^{-w}).
 \tag{2}
\]
The identities \(F(b)=6^{-\theta}\) and \(g'(\theta)=-a\) put this tilt on the optimizing branch of the preceding rate calculation. In particular \(b'=b2^\theta<z\), because \(g(\theta)<0\) for \(\theta>\kappa\). Hence \(\mathbf E_b e^{\theta Y}=F(b')<1\). Choose \(r>\theta\) sufficiently close that
\[
    m_r=\mathbf E_b e^{rY}<1,\qquad \sqrt{x}\,2^{r-\theta}<1.
 \tag{3}
\]
This strict slack is precisely what fails at the deadline slope itself. It guarantees finite \(r\)-th moment of \(R\), by summation of products (Minkowski for \(r\ge1\), subadditivity for smaller \(r\)).

There is no atom in \(R\). If its law had a positive maximal atom, the finite set of maximizers would be taken to itself by the inverse of each positive-probability affine map \(v\mapsto 1/3+e^Yv\). Indeed averaging the preimage masses could attain the maximum only if every preimage attained it; injectivity then gives a permutation. Increasing maps permuting a finite set fix its points. The two maps for lengths 2 and 3 have different fixed points, giving a contradiction.

## Bridge domination and the phase

The lattice length sum has span one (the law charges 2 and 3). For fixed \(o,k\) and \(n=\lfloor ct\rfloor+k\), the local limit on the remaining \(n-j\) letters shows that any fixed reversed prefix of length \(j\) has asymptotically its unconditional law under the bridge \(C_n=t+o\). The endpoint's displacement from its mean is \(O(1)\), and each fixed prefix changes it by \(O(1)\). The uniform \(O((n-j+1)^{-1/2})\) LLT bound permits summing over all values of this fixed prefix. The exponential step tail ensures the required lattice LLT.

For completeness the same bound controls both the reverse tail and the summation in (2). Let \(V_j=e^{Y_1+\cdots+Y_j}\). For \(1\le j\le n-1\), independence of the remaining letters gives, uniformly in the clock label,
\[
 \mathbf E_b[V_j^r;\ C_n=t+o,\ell_1>o]
 \ll (n-j+1)^{-1/2}m_r^{j-1}
                     \mathbf E_b[e^{rY_1};\ell_1>o].
\]
The \(j=0\) contribution instead uses \(\mathbf P_b(\ell_1>o)\), and \(n=1\) is covered by the trivial bound. Split the sum at \(n/2\): in the first piece the LLT costs \(O(n^{-1/2})\); in the second \(m_r^{j-1}\) is exponentially small. Applying Minkowski or subadditivity as appropriate yields
\[
 \mathbf E_b[R_n^r;\ C_n=t+o,\ell_1>o]
 \ll n^{-1/2}\mathbf E_b[1+e^{rY_1};\ell_1>o].
 \tag{4}
\]
If only terms \(j\ge K\) are kept, the same estimate has a further \(O(\rho^K)\), for some \(\rho<1\), in the limit \(n\to\infty\). Thus the full reverse functional can be inserted after the finite-prefix LLT. By atomlessness the threshold in (2) varies continuously with the phase; convergence of the fixed-index terms is uniform for that phase in \([0,1]\).

For summability put \(w'=w-\gamma o\). The prefactor left in (2) is \((b')^{-o}A^{w'}\); acceptance means \(R_n\ge6^{-w'}\). For \(w'\ge0\) use just the local limit bound on the clock and the guard \(\mathbf P_b(\ell_1>o)\). For \(w'<0\) use (4) and Markov to gain \(6^{rw'}\). The length tail is geometric with base \(b\sqrt x\) per unit length, and the marked exponential-moment tail is bounded by \(O((b2^r\sqrt x)^o)\). After multiplying by \((b')^{-o}\), (3) supplies exponential decay in \(o\). Independently the weights in \(w'\) decay geometrically on either side, by \(A^{w'}\) or \(6^{(r-\theta)w'}\). This dominates the full sum for \(n\ge ct/2\); for \(n<ct/2\), \(w'\le-ct/2\), so the extra \(\sqrt t\) allowed by the trivial bound \(n^{-1/2}\le1\) is harmless. Taking the fixed-index local limit proves (1) with the stated constant. The same summation gives continuity and periodicity (increment the index \(k\) after translating \(\phi\) by one); strict positivity follows for each phase already from \(o=0\) and a sufficiently large positive \(k\), since \(R\ge1\).

## Nonconstancy near the geometric edge

With the Fourier convention \(\widehat{\mathcal P}(j)=\int_0^1\mathcal P(\phi)e^{-2\pi ij\phi}\,d\phi\), set \(\lambda_j=\theta-2\pi ij/\log6\). Integration of each log-threshold half-line gives
\[
 \widehat{\mathcal P}(j)=\frac1{\lambda_j\log6}
           \sum_{o\ge0}(b2^{\lambda_j})^{-o}
                  \mathbf E_b[R^{\lambda_j};\ell_1>o].
 \tag{5}
\]
This follows by unfolding \(k-\phi\) to the real line. Absolute convergence follows from the preceding exponential moment and guarded tail bounds.

As \(a\uparrow a_{\max}\), \(b\downarrow0\), \(\theta\uparrow\infty\), and \(b'\downarrow0\) because \(A\asymp b^2\) and \(2\gamma<1\). Write \(M_\ell=1/3+e^{Y}=(2^\ell+2)/6\). We have \(R\ge1\) and the affine relation \(R=1/3+e^{Y_1}R'\). For length two its map is \(1/3+(2/3)R'\); by convexity at \(\theta\ge1\), its excess \(\theta\)-moment is at most \(2/3\) times that of \(R'\). On all other letters \(R\le M_\ell R'\), and
\[
 \frac{M_\ell}{2^{\ell-2}}\le5/6 \quad(\ell\ge3).
\]
Consequently \(U_b=\sum_{\ell\ge3}\mathbf P_b(\ell)M_\ell^\theta=o(1)\): after factoring \(b^2/A=O(1)\), these terms are bounded by \(p_\ell(b')^{\ell-2}(5/6)^\theta\). The moment inequality
\[
 \mathbf E_b R^\theta-1
 \le\tfrac23(\mathbf E_b R^\theta-1)+U_b\mathbf E_b R^\theta
\]
now proves \(\mathbf E_b R^\theta\to1\); also \(R\to1\) in probability.

In (5) multiply by \(\lambda_j\log6\,b2^{\lambda_j}\). The length-two letter contributes at \(o=0,1\); the first weight tends to zero, the second is one, and its conditional complex moment tends to one by the last moment estimate. All \(\ell\ge3\) contribute \(o(1)\) in total: their scaled guard weights are at most \((b')^{-(\ell-2)}/(1-b')\), whose product with \(\mathbf P_b(\ell)M_\ell^\theta\) is bounded by \(O(p_\ell)(5/6)^\theta\), times the bounded moment of \(R'\). Thus the scaled Fourier coefficient tends to **one** for each fixed \(j\). In particular \(j=1\) is nonzero sufficiently near the edge. For irrational \(c\) the sampled clocks run densely through the phase; rational \(c\) sees just its finite phase orbit.

**Dictionary.** The [formal multiplier phase](collatz_haar_geometric_rare_multiplier_phase_and_affine_rate_20261211.md) uses a scalar endpoint and a last-letter guard. The physical affine filter needs the *joint* guard and the reversed-perpetuity read. Treating them as independent would give a different coefficient. Reversal here is word reversal under an iid bridge, not tournament converse or a Collatz convergence result.

The small replay checks the full affine identity against reversed products and the uniform geometric inequality used in the phase proof.

```js

const check=(x,s)=>{if(!x)throw Error(s)};
function walk(w,n){
 if(n){for(let L=2;L<=6;L++){w.push(L);walk(w,n-1);w.pop();}return;}
 let A=1n,B=1n,U=0n,V=1n;
 for(const L of w){const m=2n**BigInt(L-1);U=(m*U-V);V*=3n;A*=m;B*=3n;}
 // The iterate from zero is -exp(S_n) D_n.
 let RN=0n,RD=3n,N=1n,D=1n;
 for(let j=w.length-1;j>=0;j--){
  RN=RN*D+N*RD/3n;RD*=D;
  const L=w[j];N*=2n**BigInt(L-1);D*=3n;
 }
 check(-U*RD===V*RN,"reversed affine debt");
 checks++;
}
let checks=0;for(let n=1;n<=6;n++)walk([],n);
for(let l=3;l<=100;l++)
 check(6n*(2n**BigInt(l-2))*5n>=6n*(2n**BigInt(l)+2n),"five-sixths bound");
console.log({checks});
```
