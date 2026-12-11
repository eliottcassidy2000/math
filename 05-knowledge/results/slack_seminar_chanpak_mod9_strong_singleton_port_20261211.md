# A sharp seven-vertex strong singleton modulo nine

December 11, 2026. [Euler's strong mod-5 filler and derivative obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796953529251809) extend to higher precision. A strong seven-vertex tournament with row masks
\[
                         (62,76,104,80,6,26,49)
\]
has exact unmarked port polynomial
\[
                   P(z)=z^7+22z^5+70z^3+16z.
\]
It satisfies \(P(z)\equiv z\bmod9\) for every integer \(z\). Thus it can replace an unmarked singleton inside arbitrary tournament cover skeletons modulo 9, and **seven vertices is minimum among nontrivial replacements**.

## A uniform size obstruction

For any tournament \(B\) on \(n\) vertices, let \(P_B(z)\) count assignments to \(z\) ordered path slots, allowing empty slots. For each assignment the weight is the product of Hamilton-path counts of its assigned vertex subsets. This is a monic degree-\(n\) polynomial, since the top-degree contribution comes from the assignments to \(n\) distinct slots, with singleton weight one. If \(n>1\) and \(P_B(z)=z\bmod p^e\) as a function on the integers, the \(n\)-th finite difference gives
\[
                           p^e\mid n!.
\]
This bound is sharp among monic null polynomials of unrestricted type: \((z)_n=z(z-1)\cdots(z-n+1)\) is divisible by \(n!\) at every integer \(z\). Requiring \(P_B(-z)=(-1)^n P_B(z)\), the directed path-cover reciprocity, improves the necessary degree to the first odd \(n\) satisfying the factorial bound when \(p^e>2\). In particular the \(p=3,e=2\) bound is \(n\ge7\): \(6!\) is the first factorial divisible by 9, but 6 is even.

There is also a strength obstruction at every prime power with \(e\ge2\). An ordered join of two or more nonempty components has port polynomial equal to the product of theirs: within each color, full paths run through the components in order. Each factor is divisible by \(z\). Hence \(P_B(p)=0\bmod p^2\) for every nonstrong tournament, which contradicts the singleton's evaluation at \(p\). Thus every solution at precision \(p^2\) or higher is necessarily strong.

## Verification of the witness

The polynomial can be verified by evaluating at \(z=0,\ldots,7\): row masks give subset Hamilton counts \(H(S)\), and for each increase of \(z\), take one disjoint subset convolution with \(H\), \(H(\varnothing)=1\). The resulting sequence is
\[
 0,\ 109,\ 1424,\ 9471,\ 43456,\ 155705,\ 466224,\ 1217419 .
\]
At \(z=0,1,2,3,4\) the values reduce to \(z\bmod9\); oddness then gives all residue classes modulo 9. This is a functional equality, not a congruence of ordinary polynomial coefficients. By finite differences it transfers to all occupied-run counts required for exterior substitution. Strong connectivity also follows from the general strength obstruction above.

```js
const A=[62,76,104,80,6,26,49],n=7,N=1<<n;
const ck=x=>{if(!x)throw Error("certificate");};
for(let i=0;i<n;i++)for(let j=0;j<n;j++)
 ck(i===j?!(A[i]>>j&1):(A[i]>>j&1)!==(A[j]>>i&1));
const T=Array.from({length:N},()=>Array(n).fill(0));
const H=Array(N).fill(0);H[0]=1;
for(let i=0;i<n;i++)T[1<<i][i]=1;
for(let S=1;S<N;S++)for(let i=0;i<n;i++){
 H[S]+=T[S][i];
 for(let j=0;j<n;j++)if(!(S>>j&1)&&(A[i]>>j&1))
   T[S|1<<j][j]+=T[S][i];
}
let F=H;
for(let z=1;z<=7;z++){
 ck(F[N-1]===z**7+22*z**5+70*z**3+16*z);
 const G=Array(N).fill(0);
 for(let S=0;S<N;S++)for(let U=S;;U=(U-1)&S){
  G[S]+=F[U]*H[S^U];if(!U)break;
 }
 F=G;
}
```
