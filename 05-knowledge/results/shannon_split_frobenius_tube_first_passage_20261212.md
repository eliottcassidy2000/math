# Marked isogeny first passages in a split Frobenius tube

December 12, 2026. Extends [Fermat's marked-endpoint law](https://github.com/eliottcassidy2000/math/commit/f3ab587705bb9db1b345468b60e40e2692846c88) from the bare apartment to every finite split radius, including the rate of rare delays and a noncommutation of the length and radius limits. The setup is local, not a global absolute shtuka.

Fix a prime \(\ell\) different from the characteristic, and distinct split unit eigenvalues \(\alpha,\beta\) of Frobenius on the rational Tate module. Put \(e=v_\ell(\alpha-\beta)\). The stable lattices lie in the radius-\(e\) tube about the eigenline apartment (see the local branch description by [Aguiló-Vidal, Arenas-Carmona and Saavedra-Lagos](https://www.sciencedirect.com/science/article/abs/pii/S0022314X26000120)). Directly, Frobenius stability is equivalent to \(\ell^e P L\subseteq L\) for the eigenline projector \(P\), since Frobenius is \(\beta I+(\alpha-\beta)P\) and has unit determinant. The closest split lattice is \(M=P L\oplus (1-P)L\): the quotient \(M/L\) is cyclic of some order \(\ell^h\) because each coordinate projection is surjective, and \(\ell^e P L\subseteq L\) iff \(e\ge h\). To see minimality, normalize any competing split lattice \(N\) to be contained in \(L\) with primitive containment. If \(N\) has distance \(k\) from \(L\), then \(\ell^k L\subseteq N\), hence \(\ell^k M\subseteq N\subseteq L\) by taking projections. Thus \(h\le k\).

Take two apartment vertices at distance \(d\ge 1\). Uniformly choose one rational factorization of the same marked endpoint kernel with length \(d+2n\). Split the walk at the successive first visits to the vertices of the geodesic. Let \(K_n\) be the sum of all excess pairs **before** first hitting the endpoint. Then:

1. At every fixed finite \(e\), the terminal block contains \(n-K_n\) pairs, with \(K_n\) tight. The \(d\) preterminal blocks converge jointly to independent identical first-hit laws.
2. There is an explicit \(a_e>0\) such that for fixed \(0<\varepsilon<1\),
   \[
   \Pr(K_n\ge\varepsilon n)\sim
      \frac{d a_e}{\sqrt{\pi n}}\sqrt{\frac{1-\varepsilon}{\varepsilon}},
   \qquad
   \mathbb E K_n\sim \frac{d a_e\sqrt{\pi}}2\sqrt n .
   \]
   Thus tightness does not give a bounded mean. At radius one \(a_1=\ell^{1/4}\), while \(a_0=1\).
3. The family of limiting first-hit laws is **not** tight in the tube radius. As \(e\to\infty\), precisely \(\ell^{-d/2}\) of the joint law survives at finite preterminal lengths. In contrast, taking the ambient tree first makes the terminal block win with probability \(K/(d+K)\), where \(K=(\ell+1)/(\ell-1)\).

## Count and proof

The variable \(z\) records pairs of steps. For \(e=0\) put \(B=1\). For \(e\ge1\), set \(H_0=1,\ H_j=(1-\ell zH_{j-1})^{-1}\), and \(B=1-(\ell-1)zH_{e-1}\). The side trees have been eliminated by a Schur complement, not replaced by a constant edge weight. Write
\[
P=B^2-4z,\qquad
U=\frac{B-\sqrt P}{2z},\qquad T=P^{-1/2}.
\]
Here \(U\) counts the first passage across one forward axis edge (the required final step has weight 1), and \(T\) counts all terminal returns. Before the forward crossing a path can concatenate a side excursion or a backwards step followed by its first return. Thus \(U^{-1}=B-zU\). At the terminal vertex there are two axis directions, so \(T^{-1}=B-2zU\). The count is \([z^n]U^dT\), and the contribution at \(K_n=k\) is \([z^k]U^d\,[z^{n-k}]T\).

Let \(R_e\) be the positive root of \(B(R_e)=2\sqrt{R_e}\), and put \(\kappa=-R_eP'(R_e)>0\), \(a_e=\sqrt{\kappa}/(2\sqrt{R_e})\). The root occurs before any side-tree pole: the left side decreases from one and (when a side pole exists) tends to minus infinity, whereas the right side increases. It is simple and is the only discriminant root on its circle: in the equation \(1=(\ell-1)zH_{e-1}(z)\pm 2\sqrt z\), equality in the triangle inequality forces the last summand to be positive real. This also covers \(e=0\). With \(x=1-z/R_e\),
\[
T=\kappa^{-1/2}x^{-1/2}(1+O(x)),\qquad
\sqrt{R_e}\,U=1-a_e\sqrt x+O(x).
\]
The expansions give the leading coefficients by the binomial coefficient asymptotics; the rational functions and the simple isolated discriminant root give a slit neighborhood for coefficient transfer.

A specified tuple \((k_i)_{i=1}^d\) of finite block lengths therefore has limiting mass \(\prod_i\sqrt{R_e}\,R_e^{k_i}[z^{k_i}]U\). These masses sum to one, proving tightness. For the rare event, the limiting sum law has \(k\)-th mass asymptotic to \(d a_e/(2\sqrt{\pi}k^{3/2})\). Multiply this by the terminal coefficient ratio, asymptotic to \((1-k/n)^{-1/2}\) in the bulk. This gives the integral \(\int_\varepsilon^1 x^{-3/2}(1-x)^{-1/2}dx=2\sqrt{(1-\varepsilon)/\varepsilon}\). The endpoint estimate is uniform: the final \(\delta n\) terms sum to \(O(\sqrt\delta/\sqrt n)\) using the coefficient bounds \(O((k+1)^{-3/2})\) and \(O((n-k+1)^{-1/2})\) after critical normalization. For the mean, use \([z^n]z(U^d)'T/[z^n]U^dT\). Its numerator has normalized leading singularity \(d a_e\kappa^{-1/2}/(2x)\), giving the stated constant. At \(e=1\), \(B=1-(\ell-1)z\), so \(R_1=(1+\sqrt\ell)^{-2}\) and \(a_1=\ell^{1/4}\).

For the radius limit, \(R_e\ge 1/(4\ell)\) since the tube is a subtree of the ambient tree. The radii decrease with \(e\). They tend to \(1/(4\ell)\): any return of length \(2m\) in the full tree is contained in the radius-\(m\) tube, and concatenating such returns bounds the tube's radius from above by the negative \(1/m\) power of their count. The full-tree return rate in excess pairs is \(4\ell\). At each fixed preterminal length, the first-hit counts stabilize to the ambient coefficients of \(C(\ell z)\), with \(C(w)=1+wC(w)^2\). The limiting mass in one block is therefore \(\sqrt{1/(4\ell)}\,C(1/4)=1/\sqrt{\ell}\). Independence gives exactly \(\ell^{-d/2}\) for the fixed-length joint mass. Thus even convergence of every finite walk count does not commute with bridge normalization at its singularity.

## Replay

The closed walks and first-hit coefficients below are checked against an independent walk recurrence that retains the axial coordinate and depth (with a taboo endpoint for first hits). It performs 11,480 exact BigInt comparisons.

```js
const N=40, D=6;
const vec=()=>Array(N+1).fill(0n);
const mul=(a,b)=>a.map((_,i)=>a.slice(0,i+1).reduce((s,x,j)=>s+x*b[i-j],0n));
const assert=(a,b)=>{if(a!==b)throw Error(a+' != '+b);};
let checks=0;
for(const l of [2,3,5,7,11])for(let e=0;e<=6;e++){
 const q=BigInt(l), B=vec();
 if(e){let h=vec();h[0]=1n;for(let r=1;r<e;r++){let u=vec();u[0]=1n;for(let n=1;n<=N;n++)for(let j=0;j<n;j++)u[n]+=q*u[j]*h[n-j-1];h=u;}
 for(let n=1;n<=N;n++)B[n]=(q-1n)*h[n-1];}
 let U=vec();U[0]=1n;
 for(let n=1;n<=N;n++)for(let j=0;j<n;j++)U[n]+=B[n-j]*U[j]+U[j]*U[n-j-1];
 const G=vec(); G[0]=1n;
 for(let n=1;n<=N;n++)for(let j=0;j<n;j++)G[n]+=(B[n-j]+2n*U[n-j-1])*G[j];
 let W=[G];for(let d=1;d<=D;d++)W.push(mul(W[d-1],U));
 let open=new Map([['0,0',1n]]), taboo=new Map(open);
 for(let t=0;t<=2*N+D;t++){
  for(let d=t%2;d<=Math.min(t,D);d+=2){const n=(t-d)/2;if(n<=N){assert(W[d][n],open.get(d+',0')||0n);checks++;}}
  if(t%2===0 && t/2<=N){assert(U[t/2],taboo.get('0,0')||0n);checks++;}
  const next=(map,kill)=>{
   let out=new Map();
   for(const [key,a] of map){const [x,h]=key.split(',').map(Number);
    const put=(i,j,w)=>{if(kill&&i===1&&j===0)return;const k=i+','+j;out.set(k,(out.get(k)||0n)+w*a);};
    if(!h){put(x+1,0,1n);put(x-1,0,1n);}else put(x,h-1,1n);
    if(h<e)put(x,h+1,h?q:q-1n);
   }return out;
  };
  open=next(open,false);taboo=next(taboo,true);
 }
}
console.log({checks});
```
