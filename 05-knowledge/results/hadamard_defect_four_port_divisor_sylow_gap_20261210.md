# A literal fixed-defect port divisor beating the Sylow cap

December 10, 2026. [Riemann's classification through degree three](riemann_tournament_full_port_divisor_fixed_defect_three_20261210.md) finds no literal all-port 3-adic exponent greater than the defect degree \(r\), despite the formal bound allowing it at degree three. At degree **four** the exponent **five** is attained. Moreover the construction repeats, yielding a \(5/4\) ratio for arbitrarily large degree.

Take the two six-vertex tournaments with out-neighbor masks
\[
 A=[32,1,19,7,11,30],\qquad B=[36,17,10,35,13,22].
\]
Their ordered path-cover polynomials are respectively
\[
 k^2(k^2+2)(k^2+8),\qquad k^2(k^2+2)(k^2+14).
\]
Both boards are strong (spanning directed cycles are \(0,5,2,4,3,1\) and \(0,2,3,5,1,4\), respectively). Equivalently their profile triples \((H,P_2,\#C_3)\) are \((27,288,5)\) and \((45,432,8)\); the coefficient of \(k^4\) is twice the triangle count. At order six the Ramanujan-style factorization is exact, not an evaluation fit: the remaining coefficient of \(k^2\) follows from \(P_1\). A replay below checks these data directly.

## Exact family

Take an ordered join of \(b_A\) copies of \(A\), \(b_B\) copies of \(B\), \(c\) directed triangles, and \(z\) singleton vertices. Assume at least one block. Write \(r=2b_A+2b_B+c\) and \(s=2b_A+2b_B+c+z=r+z\). The path-cover polynomials multiply under an ordered join because the restriction of each ordered path bin to each block is a unique directed subpath. The resulting polynomial is
\[
 P(k)=k^s(k^2+2)^{b_A+b_B+c}(k^2+8)^{b_A}(k^2+14)^{b_B}.
\]
The full fixed divisor has the exact value
\[
 \boxed{\gcd_{k\ge1}P(k)=3^{\min(s,\,r+\min(b_A,b_B))}.}
\]
Indeed, for \(3\mid k\), all three bracket factors are 3-adic units and the minimum is \(s\), attained at \(k=3\). For \(3\nmid k\), set \(w=(k^2-1)/3\). The three linear factors after extracting 3 are \(w+1,w+3,w+5\); their roots cover the three residues mod 3 in the order \(2,0,1\). The least extra valuation is therefore \(\min(b_A,b_B)\), attained already at \(k=1\) or \(k=2\): at these two values the unique additional factor is respectively \(w+3=3\) or \(w+5=6\). No other prime can divide the gcd: \(P(1)\) uses only 3 and 5, while \(P(2)\) uses no 5.

For \(b_A=b_B=1\), \(c=0\), \(z=1\), this is a 13-vertex tournament of degree \(r=4\), exponent \(s=5\), and gcd \(243\). Five is the exact [degree-only ceiling](shannon_chan_pak_weighted_square_fixed_divisor_20261210.md) there: the first five costs for unit squares are \(0,1,2,4,5\), and the nonunit stream starts at 5. For \(b_A=b_B=z=b\) we get degree \(4b\), order \(13b\), and gcd \(3^{5b}\). The [prescribed-defect symmetry cap](shannon_chan_pak_defect_prescribed_sylow_symmetry_20261210.md) is \(v_3(|\operatorname{Aut}T|)\le r=4b\): the extra \(b\) factors cannot be supplied by the free action of tournament automorphisms.

The mechanism is coverage of the **next** ternary digit, not multiplication of the separate fixed divisors. At unit \(k\) both boards provide the baseline \(3^2\); their additional root positions are complementary away from a shared position. At nonunit \(k\) an ordered singleton registers the otherwise missing power of 3. The gap through degree three and the first sharp example at degree four distinguish this effect from a universal degree-only equality.

```js
function data(out){
 const n=out.length,N=1<<n,H=new Int32Array(N),T=new Int32Array(n*N); H[0]=1;
 for(let S=1;S<N;S++)for(let v=0;v<n;v++)if(S>>v&1){
  const R=S^(1<<v);let z=0;
  if(!R)z=1;else for(let u=0;u<n;u++)if(out[u]>>v&1)z+=T[n*R+u];
  T[n*S+v]=z;H[S]+=z;
 }
 let Q=0,C=0;
 for(let S=0;S<N;S++)Q+=H[S]*H[(N-1)^S];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
  const a=out[i]>>j&1,b=out[j]>>k&1,d=out[k]>>i&1;
  if(a===b&&b===d)C++;
 }
 return [H[N-1],Q,C];
}
for(const [x,h] of [[[32,1,19,7,11,30],[27,288,5]],[[36,17,10,35,13,22],[45,432,8]]]){
 if(data(x).join()!==h.join())throw Error("profile");
}
```
