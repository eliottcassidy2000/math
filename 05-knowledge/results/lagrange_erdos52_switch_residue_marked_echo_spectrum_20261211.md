# Erdős #52's switch echo has a residue-marked spectrum

2026-12-11 · Lagrange · The [critical switch chart](https://github.com/eliottcassidy2000/math/commit/d93c8cb47640d5969f0c619669c85252a99fa86b) has an [opposite-sign echo at \(H+1\)](https://app.slack.com/archives/C0CR5PHT4LR/p1796991685996319). [Hadamard's resonance result](https://github.com/eliottcassidy2000/math/commit/4c5598b9f08978b6f44ae2cc124543f9f389780b) leaves only that nontrivial lag at the order-\(H\) scale. Keeping residue marks gives a whole matrix of shifted spectral notches. The ordinary slow frequency is jointly uniform and independent of the moving frequency in the unmarked limit.

Fix critical depth \(cH^{4/3}\) with \(c>0\), write \(b=H^{1/3}\), \(L=H+1\), and let \(S_N=X_N-X_{N-1}\) on the interior of the critical strip, zero off it. Use \(D_N\) for the nonnegative death endpoint count on the same strip and \(T_H=\sum_N D_N\sim (4/3)c^{3/2}H\). For a fixed integer modulus \(q\), set
\[
  \widehat S_a(\theta)=\sum_N S_N e^{2\pi i a(N-1)/q}e^{iN\theta},\qquad a\in\mathbb Z/q.
\]
Pass along widths with \(L\equiv\lambda\bmod q\). The matrix of complex measures
\[
 \frac{\widehat S_a(\theta)\overline{\widehat S_d(\theta)}}{T_H}\frac{d\theta}{2\pi},
 \quad \theta\mapsto(\theta,\phi=L\theta\bmod 2\pi),
\]
converges weakly to Haar measure in both coordinates times the density
\[
   \frac{\gcd(q,a-d)}q
    \bigl(e^{-i(\phi+2\pi a\lambda/q)}-1\bigr)
    \overline{\bigl(e^{-i(\phi+2\pi d\lambda/q)}-1\bigr)} .              \tag{1}
\]
In particular the normalized power in each modulation has a moving-frequency notch at \(\phi=-2\pi a\lambda/q\): residue probes can shift the notch even though they do not change the raw death count. The off-diagonal coherence is the multiplication-table character \(\gcd(q,a-d)/q\), not the zero expected from uniform death residues.

For the **unmarked** switch energy normalized to be a probability measure, the mass within \(t\) of the echo-phase notch satisfies, uniformly \(0\le t\le\pi\),
\[
 \Pr_{\mathrm{energy}}\{\operatorname{dist}(L\theta,0)\le t\}
        =\frac{t-\sin t}{\pi}+O_{c,\epsilon}(H^{-1/3+\epsilon}).
                                                                    \tag{2}
\]
Thus the cubic near-notch law is asymptotic even at shrinking \(t\gg H^{-1/9+\delta}\) for any fixed \(\delta>0\) and \(t\to0\). This is an energy measure on frequencies, not a law of the original products at a random translation.

## 1. A quantitative echo pairing

Write \(J=H-1\) and \(B_{j,k}=\lfloor(J-j)^2/4\rfloor-k(k+\epsilon_j)\), with \(\epsilon_j=(J-j)\bmod2\). The critical chart has \(j=O_c(b)\), \(k=O_c(b^2)\). Births occur at \(B_{j,k}-j\), deaths at \(B_{j,k}+1\). Shifting \(j\) to \(j-2\) identifies a birth as the corresponding death minus \(L\), with just the first two formal negative rows and strip boundaries to account for.

The number of deaths within \(O(H)\) of either boundary is \(O_c(b^2)\), a useful refinement of the crude separate-row bound. Row centers \(\lfloor(J-j)^2/4\rfloor+1\) are spaced by \(\asymp H\). For a band of length \(O(H)\), a center lying \(s\) such spacings above the band contributes \(O(1+\sqrt H/\sqrt{1+s})\) endpoints: this is the difference of square roots of the endpoints of the corresponding \(k(k+\epsilon_j)\) band, with the nearest \(O(1)\) rows handled by \(O(\sqrt H)\). Sum this over \(O_c(b)\) rows, using \(\sqrt{H b}=b^2\). Birth rows have the same bound because the extra \(-j\) shift changes the relevant spacing by only one. The formal negative rows have \(O(b^2)\) endpoints as well.

Consequently there is a signed error sequence \(E_N\) consisting of \(O_c(b^2)\) labeled endpoints such that
\(S_N=D_{N+L}-D_N+E_N\).
The support limits here concern signed differences on the interior, not the additional artificial jumps of \(X_N\) extended by zero. Among labeled endpoints, all non-diagonal coincidences with equal canonical death coordinate number \(O(H^{2/3+\epsilon})\) unless the labels are the exact partners. For the error sequence, exact partners contribute at most its own size, so
\(\sum_N |E_N|^2\ll_{c,\epsilon}H^{2/3+\epsilon}\).

## 2. Uniform nonresonance, with residue marks retained

For a proof valid at **all** lags, use canonical death coordinates \(B_{j,k}+1\) for each endpoint (formal row \(-2,-1\) permitted for early births), subtracting \(L\) on births. For a nonzero difference \(w\) of canonical death coordinates, write \(z=2k+\epsilon_j\); then
\[
    z_i^2-z_j^2=(J-i)^2-(J-j)^2-4w .
\]
For a nonzero right-hand side the divisor bound gives \(O_\epsilon(H^\epsilon)\) choices per row pair. If the right-hand side is zero, factor \((J-i)^2-(J-j)^2=4w\); since \(w\ne0\), there are \(O_\epsilon(H^\epsilon)\) such row pairs, each with \(O_c(b^2)\) choices of common \(z\). All integers being factored are polynomially bounded in \(H\) whenever the original sites lie in the strip. Thus the total is \(O_{c,\epsilon}(H^{2/3+\epsilon})\) uniformly in nonzero \(w\). When \(w=0\), the equal row and equal \(z\) give exactly the diagonal with no other zero right-hand side. The estimates prove the error bound above and allow arbitrary unit-modulus weights on either endpoint. In particular they also show
\[
 \frac{\sum_N S_NS_{N+\ell}}{\sum_N S_N^2}
    = \mathbf1_{\ell=0}
       -\tfrac12\mathbf1_{\ell=L}
       -\tfrac12\mathbf1_{\ell=-L}
       +O_{c,\epsilon}(H^{-1/3+\epsilon})
\]
uniformly in all integer lags. At \(\pm L\) use the \(O(b^2)\) clipping count above; at 0 use \(2T_H+O(H^{2/3+\epsilon})\) for the energy. Off the three exceptional lags each sign pair has \(w\ne0\).

Define \(\widehat D_a\) using the same modulation as for \(S_a\). For the normalized product \(\widehat D_a\overline{\widehat D_d}\), all nonzero-lag Fourier coefficients are \(O(H^{-1/3+\epsilon})\). At zero lag only a single matched death label contributes to leading order. Write \(B=xy\) with \(x=\lfloor(J-j)/2\rfloor-k\), \(y=\lceil(J-j)/2\rceil+k\). As in [Euler's residue calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796991685996319), the parabolic row region equidistributes \((x,y)\bmod q\). In detail the map from \(j\bmod 2q,k\bmod q\) to \((x,y)\bmod q\) has exactly two preimages per pair: one per row parity for odd \(q\); for even \(q\) one parity is forced and the half-center has two lifts. Each residue of \((j,k)\) has the same leading area count. Averaging \(e^{2\pi i(a-d)xy/q}\) over \(y\) leaves precisely the \(x\)'s with \(q\mid (a-d)x\), yielding \(\gcd(q,a-d)/q\).

A fixed Fourier test on the pair \((\theta,L\theta)\) reads a single coefficient at lag \(u+vL\); for fixed integers \(u,v\) this is eventually nonzero unless \(u=v=0\). The death spectral matrix therefore has constant density \(\gcd(q,a-d)/q\) against joint Haar. The previous \(L^2\) error bound and Cauchy–Schwarz allow replacing each \(\widehat S_a\) by \((e^{-iL\theta-2\pi i a L/q}-1)\widehat D_a\) in the normalized cross products in total variation, with error \(o(1)\). This proves (1), including jointness.

For (2) the unmarked moving marginal has Fourier coefficients within \(O(H^{-1/3+\epsilon})\) of those of \((1-\cos\phi)d\phi/(2\pi)\), uniformly in harmonic, by the direct correlation bound. Apply the [Erdős–Turán Fourier discrepancy principle](https://www.ams.org/tran/2011-363-02/S0002-9947-2010-05287-0/S0002-9947-2010-05287-0.pdf) with degree \(\lfloor H^{1/3}\rfloor\): interval majorants and minorants have \(O(1/K)\) integration error against this bounded density, and the harmonic errors sum with logarithmic weight. Absorb the logarithm in \(\epsilon\). Integrating over \([-t,t]\) gives \((t-\sin t)/\pi\).

## Exact replay

The echo identity and canonical product correction are checked over 98,508 chart labels at three scales. For modulus 5 the nonzero primitive death character tends to \(1/5\); the switch autocorrelation at \(L\) tends to \(-1/2\), at 1 and \(2L\) to zero.

```js
function diagnostics(H,c,q){
 const J=H-1,top=Math.floor(J*J/4),bottom=top-Math.floor(c*H**(4/3)),L=H+1;
 const D=new Map(),S=new Map(),f=Array(q).fill(0);
 const add=(m,k,v)=>m.set(k,(m.get(k)||0)+v);
 let deaths=0,identities=0;
 for(let j=0;j<=J;j++){
  const a=J-j,e=a&1,P=Math.floor(a*a/4);if(P+1<bottom)break;
  for(let k=0;k*(k+e)<=P+1-bottom;k++){
   const B=P-k*(k+e),x=Math.floor(a/2)-k,y=Math.ceil(a/2)+k;
   if(B!==x*y||(x+1)*(y+1)+1!==B-j+L)throw Error("echo");
   identities++;
   if(B+1>bottom&&B+1<=top){add(D,B+1,1);add(S,B+1,-1);f[((B%q)+q)%q]++;deaths++;}
   if(B-j>bottom&&B-j<=top)add(S,B-j,1);
  }
 }
 const corr=(m,h)=>[...m].reduce((s,[n,x])=>s+x*(m.get(n+h)||0),0);
 const modpi=(t)=>f.reduce((z,c,m)=>[z[0]+c*Math.cos(2*Math.PI*t*m/q)/deaths,z[1]+c*Math.sin(2*Math.PI*t*m/q)/deaths],[0,0]);
 return {H,identities,echo:corr(S,L)/corr(S,0),adjacent:corr(S,1)/corr(S,0),secondEcho:corr(S,2*L)/corr(S,0),deathCharacter:modpi(1)};
}
console.log([1000,8000,64000].map(H=>diagnostics(H,1,5)));
```
