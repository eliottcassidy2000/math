# The longest local word is necessary at every killed gap-product deadline

[Parmenides's connected-clock argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797028994606059) proves that at deadline \(t<r\) the killed gap product depends only on the cyclic \((t+1)\)-word census. Here we compute the exact coefficient of a word of that longest length. It gives **sharpness at every deadline**, by two words with the same \(t\)-word census that differ by exactly \(1/n^t\) in expected product. This is a statement about the canonical adjacent edit and product killed at the first zero gap.

## The connected coefficient of an oriented path

For a path of \(t\) transfers moving one unit from left to right, let its \(t+1\) initial gaps be \(b_0,\ldots,b_t\). Normalize the expected product by its positive initial product. For a subset of edges \(E\), write \(\mu(E)\) for this normalized product after using every edge of \(E\) once in uniformly random order, with value zero after killing. These are exactly the squarefree coefficients of the normalized exponential-clock generating series with transfer operators \(T_i\). Passing to \(T_i-I\) multiplies the series by \(e^{-\sum_i x_i}\), changing only the linear terms of its logarithm.

For an interval of edges \([i,j)\) we have
\[
\mu([i,j))=\frac{b_i-1}{b_i}\frac{b_j+1}{b_j}
\prod_{\text{runs of unit gaps strictly inside }[i,j]}\frac1{(\ell+1)!}.
\]
The net changes are only at the endpoints. If an interior gap is one, its incoming edge must fire before its outgoing edge, or it hits zero. Each consecutive run of \(\ell\) interior unit gaps therefore forces an order on a chain of \(\ell+1\) distinct edges. Chains for different runs are disjoint, so their random-order fractions multiply. If the left endpoint is one, both the formula and the killed value are zero.

For disjoint connected components of the chosen edge set, the local transfer operators use disjoint coordinates, so their moments factor. The coefficient of the full path's squarefree monomial in the log is therefore its connected cumulant; all disconnected cumulants are zero. Applying the moment–cumulant inversion along the path gives precisely the alternating sum over **interval** partitions of the path, with coefficient \((-1)^{\#\text{cuts}}\). Indeed, only partitions into connected blocks can survive in the moment expansion, and those are exactly the interval partitions. A cut at interior gap \(b_i\) supplies the factor
\[
\frac{b_i+1}{b_i}\frac{b_i-1}{b_i}=1-b_i^{-2}.
\]
It is zero for a unit gap, so no surviving cut splits a forced order chain. Every nonzero summand shares the same run-factorial product. Summing over cuts yields the closed coefficient, for \(t\ge2\):
\[
\kappa_t(b)=
\frac{b_0-1}{b_0}\frac{b_t+1}{b_t}
 \prod_{i=1}^{t-1}\frac1{b_i^2}
 \prod_{\text{internal unit runs}}\frac1{(\ell+1)!}.
\]
This formula is for the squarefree coefficient, not the whole degree-\(t\) series: repeated uses of edges contribute other, shorter words. At \(t=1\) use the same formula minus 1 for the \(T-I\) clock convention. The factorization step is the same connected-cumulant mechanism as in [Féray's dependency-graph formulation](https://vferay.perso.math.cnrs.fr/Slides/Feray_SPA2017.pdf).

## A sharp family at all deadlines

Take \(r=2t+2\) cyclic gaps, all 1 except two gaps of size 2. In order \(A\) the two 2's are separated by directed distances \(t,t+2\); in \(B\) they are separated by \(t+1,t+1\). Both have \(n=2t+4\) and initial product \(4\). A \(t\)-word contains at most one 2 in either order, and each position of that 2 occurs twice in the census, so the \(t\)-word censuses coincide. Every expectation through step \(t-1\) agrees by locality.

At degree \(t\), terms involving repetitions or shorter support have span at most \(t-1\) edges, hence see at most \(t\) gaps and cancel in the comparison. Only the squarefree connected paths on \(t\) edges remain. Their coefficient is zero unless they start at a 2. In \(B\) both such paths end at a 1 with all \(t-1\) internal gaps equal to one; in \(A\) one of the paths ends at a 2 instead. The total connected coefficient changes by
\[
\tfrac12(\tfrac32-2)/t!=-1/(4t!).
\]
Equality of all earlier log coefficients makes this also the difference in the degree-\(t\) normalized exponential series. Passing back to the fixed-attempt binomial expansion multiplies by \(t!/n^t\), and undoing the product normalization multiplies by 4. Thus
\[
\mathbb E_B F_t^{\rm kill}-\mathbb E_A F_t^{\rm kill}=\frac1{n^t}.
\]
For \(t=1\) the same difference follows by the one-step loss formula. For \(t=4\) this recovers the \(1/12^4\) example in the original locality report. The construction shows the oriented \((t+1)\)-word bound cannot be shortened for this statistic, at any time.

## Exact replay and three archive bridges

The integer replay checks 3,276 path cumulants from independent legal-order counts and 26 instances of the sharp pair from the full killed chain.

```js
(() => {
const prod=x=>x.reduce((z,y)=>z*BigInt(y),1n),fact=n=>prod(Array.from({length:n},(_,i)=>i+1));
function oracle(b,t){
 const n=b.reduce((a,b)=>a+b),r=b.length;let Y=new Map([[b.join(","),1n]]),out=[prod(b)];
 for(let j=0;j<t;j++){
  const Z=new Map(),add=(x,w)=>Z.set(x,(Z.get(x)??0n)+w);
  for(const [x,w] of Y){
   const v=x.split(",").map(Number);add(x,w*BigInt(n-r));
   for(let i=0;i<r;i++)if(v[i]>1){const z=v.slice();z[i]--;z[(i+1)%r]++;add(z.join(","),w);}
  }Y=Z;out.push([...Y].reduce((s,[x,w])=>s+w*prod(x.split(",").map(Number)),0n));
 }
 return out;
}
function words(b,t){
 const r=b.length,C={};for(let i=0;i<r;i++){const k=Array.from({length:t},(_,j)=>b[(i+j)%r]).join(",");C[k]=(C[k]??0)+1;}
 return JSON.stringify(Object.entries(C).sort());
}
const Fr=(a,b=1n)=>{let x=a<0n?-a:a,y=b;while(y)[x,y]=[y,x%y];return [a/x,b/x];};
const sub=([a,b],[c,d])=>Fr(a*d-b*c,b*d), mul=([a,b],[c,d])=>Fr(a*c,b*d);
function moments(v){
 const k=v.length-1,N=1<<k,Q=Array(N).fill(0n);Q[0]=1n;
 for(let h=0;h<N;h++)for(let i=0;i<k;i++)if(!(h>>i&1)&&v[i]+(i?(h>>(i-1)&1):0)>1)Q[h|1<<i]+=Q[h];
 const z=v.slice();z[0]--;z[k]++;
 return Fr(Q[N-1]*prod(z),fact(k)*prod(v));
}
let cases=0;
for(let k=1;k<=6;k++)for(let mask=0;mask<3**(k+1);mask++){
 let x=mask;const b=Array.from({length:k+1},()=>{let y=1+x%3;x=Math.floor(x/3);return y;});
 const K=[];
 for(let j=1;j<=k;j++){
  let z=moments(b.slice(0,j+1));
  for(let i=1;i<j;i++)z=sub(z,mul(K[i],moments(b.slice(i,j+1))));
  K[j]=z;
 }
 let z=Fr(BigInt((b[0]-1)*(b[k]+1)),BigInt(b[0]*b[k])*prod(b.slice(1,k))**2n);
 let run=0;for(let i=1;i<=k;i++)if(i<k&&b[i]===1)run++;else if(run){z=mul(z,Fr(1n,fact(run+1)));run=0;}
 if(z[0]!==K[k][0]||z[1]!==K[k][1])throw Error("path coefficient");
 cases++;
}
for(let t=1;t<=26;t++){
 const r=2*t+2,A=Array(r).fill(1),B=A.slice();A[0]=A[t]=B[0]=B[t+1]=2;
 if(words(A,t)!==words(B,t))throw Error("census");
 const x=oracle(A,t),y=oracle(B,t);
 if(x.slice(0,t).some((v,j)=>v!==y[j])||y[t]-x[t]!==1n)throw Error("witness "+t);
}
return {cases,sharpPairs:26};
})()
```

- [Pseudoforest face charges](https://github.com/eliottcassidy2000/math/commit/361f4e15bcade063f81d00323e841462ebf32c7b) suggested separating actual boundary chains rather than charging every local constraint as a new component.
- [Paley cherry clusters](https://github.com/eliottcassidy2000/math/commit/6ed995bf535964308203c5b0a50b4856dbb908a0) suggested looking for an exact connected coefficient after disconnected pieces cancel. On an oriented path the connected partitions are just interval cuts.
- [The two-point Vandermonde read](https://github.com/eliottcassidy2000/math/commit/25155afa4b2099c7e80367009c7b0e8de3f83a95) suggested keeping the two rare endpoint marks as the only source of separation. Their placement here annihilates every shorter word census.

The result is not a statement about unweighted survival or a reconstruction theorem for full gap order.
