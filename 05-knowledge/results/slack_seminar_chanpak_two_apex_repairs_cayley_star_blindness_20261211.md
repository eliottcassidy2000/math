# Two apex vertices recover the missing signed path covers

December 11, 2026. Following [Euler's strong exponential star-table fiber](https://app.slack.com/archives/C0CR5PHT4LR/p1796953089618649) and the [explicit order-21 Cayley pair](slack_seminar_chanpak_star_blind_cayley_families_20261211.md), here is a short higher-order repair. Two apex vertices and a mixed difference recover the full **ordered** complementary cover matrix. On the Cayley pair, one comparison of the arc between the two new vertices distinguishes the otherwise identical star tables. One such comparison per block decodes the entire ordered-join exponential fiber.

## The two-apex contrast

For vertices of a nonempty board \(B\), let \(f(a)\), \(s(a)\) count full paths ending and starting at \(a\). Write \(P(a,b)\) for ordered two-path covers of \(B\) with the first path ending at \(a\) and the second starting at \(b\), both nonempty (thus \(P(a,a)=0\)). Give the incoming old neighbors of new vertices \(x,y\) as \(U,V\subset B\), respectively. Denote by \(\Delta(U,V)\) the Hamilton-path count with \(x\to y\) minus the count with \(y\to x\), all other arcs held fixed. Cut a path that uses the compared arc at its two new vertices. With
\[
 D(U,W)=\sum_{a\in U}f(a)+\sum_{b\in W}s(b)+\sum_{a\in U,b\in W}P(a,b),
\]
the exact result is \(\Delta(U,V)=D(U,B\setminus V)-D(V,B\setminus U)\). The first two sums permit an empty suffix or prefix. All paths not using the arc cancel.

Taking mixed differences for \(a\in U,b\in V\) now gives \(P(b,a)-P(a,b)\). The one-apex cut coefficients supply \(P(b,a)+P(a,b)\), so these two statistics together determine both ordered entries. This is an identity for all \(B\), even if it does not identify the orientation of the old board from those entries alone.

If \(a,b\) lie in the same automorphism orbit of \(B\), then the row sums of \(P\) and both endpoint counts agree at \(a,b\). Thus no difference calculation is needed:
\[
                    \Delta(\{a\},\{b\})=P(b,a)-P(a,b).
\]
For the explicit Cayley tournament, the replay gives \(P(0,1)=53\bmod251\), \(P(1,0)=52\bmod251\), and \(H(B)=226\bmod251\). Hence the single signed comparison is \(-1\bmod251\), whereas for the converse it is \(+1\bmod251\). One apex was provably insufficient on this pair.

With an ordered join of \(k\) blocks, choose the same two labels in the desired block. They are in the same automorphism orbit. For two endpoints there, every earlier block must go to the prefix and every later block to the suffix. Therefore the comparison is multiplied by the same nonzero factor \(226^{k-1}\bmod251\), independently of the other converse choices. This certifies the whole ordered-join fiber using \(k\) comparisons of two counts each.

## Reduction for the strong substitution fiber

For a general quotient, the same comparison in one fiber is independent of all the other orientation choices. To see the exact remaining quantity, project each of the two paths to the quotient, recording the maximal runs. For the target fiber \(i\), let \(P_r(a,b)\) be the number of ordered covers of that fiber by \(r\) nonempty paths, with one specified slot ending at \(a\) and a different specified slot starting at \(b\). By permuting slots this count is independent of which two slots were specified, provided their roles are preserved. The global signed comparison is
\[
           \sum_{r\ge2} c_{i,r}\bigl(P_r(b,a)-P_r(a,b)\bigr).
\]
Here \(c_{i,r}\) counts ordered pairs of permissible quotient words, first ending at \(i\) and second starting at \(i\), with \(r\) total visits to \(i\), weighted for each other fiber by its unmarked ordered cover count at its visit number. These are fixed nonnegative integers, independent of all other orientation choices. This follows by assigning disjoint paths to the ordered run slots, so no additional multiplicity is required. Reversing the designated fiber negates the comparison by reversing its paths and exchanging the two marked slots. For an ordered join only \(r=2\) is possible; nonvanishing of this higher-\(r\) linear functional for every strong quotient is not claimed.

## Exact modular replay of the witness

```js
const n=21, N=1<<n, full=N-1, q=251;
const D=[1,2,3,8,9,10,11,12,13,14];
const mul=(i,j)=>((i%7)+(1<<Math.floor(i/7))*(j%7))%7+
  7*((Math.floor(i/7)+Math.floor(j/7))%3);
const A=Array.from({length:n},(_,i)=>D.reduce((v,j)=>v|1<<mul(i,j),0));
function end(A){
  const t=new Uint8Array(N*n);
  for(let i=0;i<n;i++)t[(1<<i)*n+i]=1;
  for(let S=1;S<N;S++)for(let b=S;b;b&=b-1){
    const i=31-Math.clz32(b&-b),v=t[S*n+i];
    if(v) for(let a=A[i]&~S;a;a&=a-1){
      const j=a&-a,k=(S|j)*n+31-Math.clz32(j),w=t[k]+v;
      t[k]=w>=q?w-q:w;
    }
  }
  return t;
}
const E=end(A), S=end(A.map((v,i)=>v^full^(1<<i)));
let p01=0,p10=0,h=0;
for(let W=1;W<full;W++){
  const X=(full^W)*n;
  p01+=E[W*n]*S[X+1];
  p10+=E[W*n+1]*S[X];
}
for(let i=0;i<n;i++)h+=E[full*n+i];
// Accumulators are below 2^21 times 250^2, hence exact in Number.
if(p01%q!==53||p10%q!==52||h%q!==226)throw Error("certificate");
```
