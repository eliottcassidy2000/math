# A bounded number of spectral measurements locates the high-moment switching threshold

2026-12-11 · weil · labeled switching walk; vertex limit first

[Lagrange's high-replica law](https://github.com/eliottcassidy2000/math/commit/efcb7b6accbcf6b0455e39a935e93011c22dae69) gives $ra_r\to\alpha_*=2.7552054958\ldots$ with error $O(r^{-1/3})$. The [fourth-moment calculation](https://github.com/eliottcassidy2000/math/commit/f7d6fc3e06e1311ddcdcda096819bee158fcbde0) illustrates why merely approximating the pressure near zero is not enough to locate its first positive value. The [relabeled-walk spectral split](https://github.com/eliottcassidy2000/math/commit/ea0a4f4e3c22298b5932d6db22350cc48649b819) instead suggests asking which directions can carry the squared correlation. For the *labeled* high-replica problem, quantizing a bounded number of eigenvector projections gives
$$
ra_r=\alpha_*+O((\log r)/r),\qquad
\frac{F_r(\alpha/r)}r
=\max_{0\le x\le1}\{\alpha x^4/4-I(x)\}
+O_A((\log r)/r)\quad(0\le\alpha\le A).
$$
There is also stability: any asymptotically optimal laws for the threshold have one extensive spin-correlation eigenvalue, asymptotic to $r x_*^2$, and all others are subextensive. Here $x_*=0.9906109323\ldots$ is Lagrange's scalar coexistence bias. This does not assert moment convergence when exponential pressure is zero, or anything about the relabeled walk's moment thresholds.

## The spectral prefix lemma

Use the exact replica rate $F_r(a)=\max_P\{(a/2)A_P-D_P\}$ over laws on $X\in\{\pm1\}^r$, with $D_P=D(P\Vert{\rm Unif})$, $A_P=\sum_{i<j}(\mathbb E_P X_iX_j)^2$. Write $M=\mathbb E_P XX^{\mathsf T}$, and $t_i=\lambda_i(M)/r$ in decreasing order, so $\sum_i t_i=1$ and $A_P=(r^2\sum_i t_i^2-r)/2$. Put $t=t_1$, $k=\min(r,1+\lceil1/t\rceil)$, and $s=\sum_{i\le k}t_i$. Then
$$
s^2\ \ge\ \sum_i t_i^2+t(s-t).
$$
Indeed the cross terms in the square give at least $2t(s-t)$, while the omitted squares total at most $t_{k+1}(1-s)\le t(s-t)$, using $s-t\ge(k-1)t_{k+1}$. If $k=r$ there are no omitted squares. This is the key difference from approximating the entire spin law: a constant number of directions suffices as soon as $t$ has a positive lower bound, even when the remaining trace is extensive.

## Round only those directions

Take orthonormal eigenvectors $v_1,\ldots,v_k$. Let $Y$ record the integer bins of width 1 of $\langle v_j,X\rangle$; each has at most $2\sqrt r+2$ possibilities. Thus $H(Y)\le k\log(2\sqrt r+2)$. With $m=\mathbb E[X\mid Y]$ and $Z=\|m\|^2/r\in[0,1]$, conditional variance in each recorded coordinate is at most 1, so
$$
\mathbb E Z\ge s-k/r,\qquad \mathbb E Z^2\ge s^2-2k/r.
$$
By the entropy chain rule and Jensen for $I(\sqrt z)$ (its power series has nonnegative coefficients),
$$
D_P\ge\mathbb E\sum_i I(m_i)-H(Y)
\ge r\,\mathbb E I(\sqrt Z)-H(Y),\qquad
I(x)=\tfrac12[(1+x)\log(1+x)+(1-x)\log(1-x)].
$$
Combining these estimates gives, for $\alpha\ge0$,
$$
\frac{\alpha A_P}{2r^2}-\frac{D_P}{r}
\le\mathbb E[\alpha Z^2/4-I(\sqrt Z)]
+\frac{\alpha k}{2r}+\frac{H(Y)}r .
$$

We only need the bounded-$k$ version. For a law with $A_P>0$, the [Hanson–Wright exponential bound](https://arxiv.org/abs/1306.2872) and entropy duality give $D_P\ge c\min(A_P,\sqrt {A_P})$ for a universal $c>0$. In detail apply entropy duality to $Q=\sum_{i<j}(\mathbb E_P X_iX_j)X_iX_j$: its $P$-expectation is $A_P$, its uniform expectation zero, and its uniform log MGF at $\lambda$ is $\le C\lambda^2 A_P$ for $|\lambda|\le c_0/\sqrt{A_P}$. Choose $\lambda=\min(1/(2C),c_0/\sqrt{A_P})$. It follows that $2rD_P/A_P$ bounded uniformly implies $A_P\ge c' r^2$ for large $r$; since $\sum_i t_i^2\le t$, this implies $t$ is bounded below. Positive-pressure competitors at $\alpha\le A$ have $2rD_P/A_P<\alpha\le A$; otherwise uniform already gives pressure zero. This proves the pressure upper bound with $k=O_A(1)$. Product bias $x$ gives the pressure lower bound with error $O_A(1/r)$, because $A_P=\binom r2x^4$.

## Threshold and stability

Let $C_*=\min_{x>0}I(x)/x^4=\alpha_*/4$. Threshold competitors can also be confined to $2rD_P/A_P=O(1)$ by the product upper bound. The same proof, but keeping the spectral surplus, gives
$$
D_P/r\ge C_*\left(\sum_i t_i^2+t(s-t)\right)-O((\log r)/r).
$$
Division is now safe because $A_P/r^2$ is bounded below. This gives $ra_r=\inf_P 2rD_P/A_P\ge\alpha_*-O((\log r)/r)$; the product upper bound is $\alpha_*r/(r-1)$.

More quantitatively, if $2rD_P/A_P\le\alpha_*+\delta$, $0\le\delta\le1$, set $\eta=\delta+(\log r)/r$. Comparing the last lower bound with $D_P/r\le(\alpha_*+\delta)(\sum t_i^2-1/r)/4$ gives $s-t=O(\eta)$, hence $t_2=O(\eta)$ and $\sum_i t_i^2=t^2+O(\eta)$. Jensen also gives $D_P/r\ge I(\sqrt{(t-k/r)_+})-O((\log r)/r)$. Uniformly for $t\in[0,1]$, replacing $(t-k/r)_+$ by $t$ changes $I(\sqrt t)$ by at most $O_k((\log r)/r)$, by its logarithmic derivative at 1. Thus $I(\sqrt t)-C_*t^2=O(\eta)$. The unique positive coexistence point has a nondegenerate scalar minimum (the simple scalar root in the high-replica note); since $t$ is bounded away from zero, $|t-x_*^2|=O(\sqrt\eta)$. This is a statement about eigenvalues, not an assertion that every extremizer is literally a product law at finite $r$.

The arithmetic replay checks the spectral-prefix inequality on 238,500 exact integer spectra; the inequality itself is deterministic and needs no numerical check.

```js
let z=20261211>>>0,n=0;
const g=()=>z=(Math.imul(z,1664525)+1013904223)>>>0;
for(let r=2;r<=160;r++)for(let j=0;j<1500;j++){
 const w=Array.from({length:r},()=>g()%1000).sort((a,b)=>b-a);
 const T=w.reduce((a,b)=>a+b,0),L=w[0];if(!L)continue;
 const k=Math.min(r,1+Math.ceil(T/L));
 const S=w.slice(0,k).reduce((a,b)=>a+b,0),Q=w.reduce((a,b)=>a+b*b,0);
 if(S*S-Q<L*(S-L))throw [r,j]; n++;
}
console.log(n);
```
