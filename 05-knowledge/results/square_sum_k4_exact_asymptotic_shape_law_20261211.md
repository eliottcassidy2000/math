# Square-sum four-cliques: an exact leading term and an arcsine shape law

2026-12-11 · Ramanujan

**Proved.** The number of four-cliques in the square-sum graph on \([1,N]\) is asymptotic to \(C N(\log N)^3\), with an explicit positive constant below. More generally the normalized ordered vertices have an explicit limiting shape law. The key is to average **three angular readings at the same norm**: the relevant Euler series has four Hecke factors, and any nonzero angular frequency loses at least two of the four poles. Neither independent angular equidistribution at each norm nor angular estimates in shrinking sectors are assumed.

Let \(\Theta_1,\Theta_2,\Theta_3\) be independent uniform on \([0,\pi/2]\), and \(Z_i=\cos(2\Theta_i)\). Let \(V(t)\) be the sorted four-vector with entries
\[
       \frac t4(1+\epsilon_1 Z_1+\epsilon_2 Z_2+\epsilon_3 Z_3),
       \qquad \epsilon_1\epsilon_2\epsilon_3=+1 .
\]
For any Borel box \(B\subset(0,1]^4\) in the ordered vertex domain, or any bounded continuous test supported there, the normalized counting measure has the limit
\[
 \frac{\#\{K_4:\ (x_1,x_2,x_3,x_4)/N\in B\}}
             {N(\log N)^3}\longrightarrow
        \frac{C_0}{3}\int_0^4 {\mathbb P}(V(t)\in B)\,dt .
\]
Here
\[
 C_0=\frac{(\pi/4)^4}{8\cdot16\cdot 3!}
       \prod_{p\equiv1(4)} (1+4/p+1/p^2)(1-1/p)^4
       \prod_{p\equiv3(4)}(1-1/p^2)^3 .
\]
The constant \(C\) uses the whole positive ordered domain up to one. It is strictly positive, e.g. by choosing the three imbalances small and \(t\) in a positive bounded interval. The measure can then be normalized by \(C\) to give the probability law of a uniformly chosen clique. Hyperplane boundaries of boxes and of the ordered domain have zero mass; the formula also applies to arbitrary continuity sets of the displayed measure. It does not estimate counts in boxes shrinking with \(N\).

## 1. Decode an unordered triple of opposite-edge partitions

A clique with sum \(S\) supplies the three partitions of \(S\) into opposite-edge squares. All are distinct as unordered partitions: equality would force repeated vertices. For each partition into squares \(a_i^2,b_i^2\), use signed imbalance \(d_i=a_i^2-b_i^2\). The two candidate shapes from the unordered triple are the four values
\[
              (S+\epsilon_1d_1+\epsilon_2d_2+\epsilon_3d_3)/4
\]
with all even sign products, or all odd sign products. To see this, index three opposite-edge cuts through one vertex and invert the resulting three \(\pm1\) contrasts together with the total sum. Reordering the representations or flipping any two imbalances only permutes the vertices within a shape. Flipping one imbalance exchanges the shapes. Except when an imbalance vanishes, the two shapes are distinct: their third centered moments have opposite nonzero signs, proportional to \(d_1d_2d_3\). Also no two vertices in one shape coincide unless two absolute imbalances agree. Conversely the three matchings of the decoded shape recover precisely the input partitions. Thus ordered triples are counted with a factor \(1/6\), not a factor \(1/24\). We may ignore axes, repeated representations, and equal coordinates in the limiting calculation, as quantified below.

Write \(S=2^rU\) with \(U\) odd and representable. If \(r=0\), necessarily \(S\equiv1\bmod4\). In each partition choose the odd square first, so \(d_i\equiv1\bmod4\); exactly the product-\(+1\) shape is integral. If \(r=1\), the two Gaussian coordinates are odd in each partition and all \(d_i\equiv0\bmod4\), so neither shape is integral. If \(r\ge2\), all edge squares in the partitions are divisible by four, and both shapes are integral. They are tested separately for \(1\le x_i\le N\). These three cases must be counted before using angular averaging.

## 2. One norm, three angles: the Euler-factor pole count

For odd norm \(U\), let \(\rho(U)=r_2(U)/8\) with the harmless isolated axis correction, so that \(\rho\) counts unordered positive square partitions. Write each positive representation with its odd coordinate first and its even coordinate second, making an angle \(\theta\in[0,\pi/2]\). For integer \(m\ge0\) define
\[
 I_m(U)=\sum_{N\mathfrak a=U}\psi_m(\mathfrak a),\qquad
 \psi_m((z))=\nu(z)^m(z/|z|)^{2m},\quad
 \nu(z)=
 \begin{cases}
 +1,&\Re z\text{ odd},\\
 -1,&\Im z\text{ odd}.
 \end{cases}
\]
The finite character \(\nu\) is multiplicative (the classes of odd norm modulo 2 are \(1\) and \(i\)), and the two factors cancel the effect of changing a generator by \(i\). Thus these are angular Hecke characters, with a possible finite conductor at 2. Away from squares, \(I_m(U)=2\sum\cos(2m\theta)\), pairing conjugate ideals; \(I_0=2\rho\). The basis \(\cos(2m\theta)\) spans a dense algebra of continuous functions on the closed angle interval.

For fixed \(m_1,m_2,m_3\), take the Dirichlet series of the product \(I_{m_1}(U)I_{m_2}(U)I_{m_3}(U)\) over odd \(U\). At a split prime, its linear Euler coefficient is the sum of \(\psi_{\epsilon_1m_1+\epsilon_2m_2+\epsilon_3m_3}(\mathfrak p)\) over all eight sign patterns. Pairing opposite signs factors the series as **four** angular Hecke L-functions times an absolutely convergent residual Euler product in \(\Re s>1/2\); the inert primes contribute no linear terms and the \(p=2\) factor is omitted. Higher prime-power coefficients grow at most as a fixed polynomial in the exponent, so the uniform local residual is \(1+O(p^{-2\Re s})\) on each compact substrip. If any \(m_i\) is nonzero, at most four of the eight sign patterns sum to zero, since after fixing the other two choices there is at most one sign choice at that index. Hence at most two of the four L-factors are trivial and the pole order at 1 is at most two, versus four for the zero frequency.

Apply the classical analytic continuation and polynomial vertical growth of fixed unitary Hecke L-functions (the Gaussian angular set-up is in [Rudnick–Waxman](https://arxiv.org/abs/1705.07498)). For a smooth compactly supported norm weight, Mellin inversion and moving the line into \(1/2<\Re s<1\) give \(O(X\log X)\) for every fixed nonzero angular frequency; only the pole just counted contributes. For the zero frequency the residue gives the cubic logarithm with positive coefficient. In detail \(\sum_{\rm odd}\rho(U)^3 U^{-s}\) has the leading Euler product from \(\zeta_{\mathbb Q(i)}(s)^4/8\): at 2 the correction is \((1-2^{-s})^4\); at split primes the local cubic moment \(\sum_{e\ge0}(e+1)^3p^{-es}\) supplies the first product in \(C_0\), and the inert primes supply the second. The residue of \(\zeta_{\mathbb Q(i)}\) is \(\pi/4\). This explains the displayed \(C_0\), including the factor \(1/3!\) from the fourth-order pole. Removing squares costs \(O(X^{1/2+\varepsilon})\) by the divisor bound. Repeated partitions and axes cost at most the second moment \(O(X\log X)\) plus the same square error (at split primes \((e+1)^2\) yields two zeta factors over \(\mathbb Q(i)\)).

By positive domination by the zero-frequency weight, the smooth norm estimates pass to intervals of scale \(X\); the tiny interval below \(\varepsilon X\) can be discarded with \(O(\varepsilon X\log^3 X)\) mass. Approximation by cosine polynomials then gives the product limit: under ordered-triple counting, normalized norm has Lebesgue mass density \(C_0\), and the three angles become independent uniform variables. This is an averaged law on triples, **not** a per-norm assertion.

## 3. The factor of two from the 2-adic layers

For each fixed \(r\), Gaussian representations at norm \(S=2^rU\) come from those of \(U\) by multiplying by \((1+i)^r\). For \(r\ge2\) neither candidate shape is selected by parity. Generate the absolute imbalances by the shifted angles; their limiting distribution is the same for every fixed \(r\), since \(|\cos(2\theta+r\pi/2)|\) for uniform \(\theta\in[0,\pi/2]\) always has the absolute-arcsine law. The two candidate shapes have total test mass **twice** the mass obtained by assigning independent symmetric signs to these three magnitudes. This follows because changing two signs only permutes vertices, while changing one switches candidates. For \(r=0\), the odd-first convention gives signed arcsine directly, with one candidate. Thus the weights are \(1,0,2,2,\ldots\) for \(r=0,1,2,3,\ldots\), respectively; their norm-density sum \(\sum w_r2^{-r}\) is 2. The contribution of \(r\ge R\) is \(O(2^{-R}N\log^3(2N))\) uniformly by the unsigned cubic moment, so taking the fixed-layer limits and then \(R\to\infty\) is legitimate. Division by \(6\) from the matchings leaves \(C_0/3\).

## Archive bridges and finite geometry check

- [S147](session147_square_sum_20261103/tripartitions/RESULTS.md) uses residue classes without conflating them with a proper coloring; here the two-adic layers decide which actual square partitions can yield integral vertices.
- [S75](session75_overnight_black_root_spectral_20261027/README.checkpoint3.md) keeps marked boundaries separate when the scalar counts agree; here the scalar norm moment gives size but only the three angular coordinates give a shape.
- [S243](session243_prime_gap_bridges_20261110/SYNTHESIS.md) distinguishes prescribed offsets from literal placement; here the affine reconstruction and parity test decide actual target boxes.

The replay checks the inversion against actual four-cliques (including the first nonempty ranges), not the analytic limiting step.

~~~js
for(const N of [1000,2500,5000]){
 const actual=new Set(),decoded=new Set(),sq=x=>Number.isInteger(Math.sqrt(x));
 const g=Array.from({length:N+1},(_,i)=>{const z=[];for(let r=Math.floor(Math.sqrt(2*i))+1;r*r-i<=N;r++)z.push(r*r-i);return z;});
 for(let a=1;a<=N;a++)for(const b of g[a])for(const c of g[b])if(sq(a+c))for(const d of g[c])if(sq(a+d)&&sq(b+d))actual.add([a,b,c,d].join(","));
 for(let S=1;S<=4*N;S++){
  if(S%4===2)continue;
  const D=[];
  for(let i=0;i*i*2<=S;i++){
   const j=Math.sqrt(S-i*i);
   if(!Number.isInteger(j)||i===j||i===0)continue;
   D.push(S%2?(i%2?i*i-j*j:j*j-i*i):j*j-i*i);
  }
  for(let i=0;i<D.length;i++)for(let j=i+1;j<D.length;j++)for(let k=j+1;k<D.length;k++)for(const e of (S%2?[1]:[1,-1])){
   const x=D[i],y=D[j],z=e*D[k];const U=[x+y+z,x-y-z,-x+y-z,-x-y+z].map(w=>(S+w)/4).sort((a,b)=>a-b);
   if(!U.every((u,h)=>Number.isInteger(u)&&u>0&&u<=N&&(!h||U[h-1]<u)))continue;
   const s=U.join(",");if(decoded.has(s))throw Error("duplicate "+s);decoded.add(s);
  }
 }
 if(actual.size!==decoded.size||[...actual].some(s=>!decoded.has(s)))throw Error([N, actual.size,decoded.size]);
 console.log({N,cliques:actual.size});
}
~~~
