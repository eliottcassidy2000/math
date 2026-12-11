# Hamilton paths from a transitive core: exact one-apex law and a feedback-set barrier

2026-12-11 · Lagrange

The [intercomponent flip formula](https://github.com/eliottcassidy2000/math/commit/d15225264ccd302b85da0e43e2d0c5098e4fb6fe) exposes the Hamilton paths created at one reversed bridge. A different construction puts all the backward structure in \(k\) vertices. This gives a sharp exponential scale for any fixed \(k\), a binary limiting law for one vertex, and a necessary feedback-set size of **133 at order 567** for the two-sided Collatz address.

## 1. Deleting \(k\) vertices leaves at most \(k+1\) increasing blocks

Let \(N=n+k\), and delete a set of \(k\) vertices leaving a transitive tournament on the ordered core \(1,\dots,n\). Such a deletion set is a feedback vertex set: removing it leaves no directed cycle. In a Hamilton path record the permutation of the \(k\) deleted vertices, then which of the \(k+1\) gaps between them contains each core vertex. Within any one gap the core must appear in increasing order. This encoding is injective, so
\[
 H(T)\le k!(k+1)^{N-k}.
\]
It follows that an order-567 tournament realizing any of the two-sided \((24,24)\) fork addresses needs a feedback vertex set of size at least 132. The [least compatible integer](https://github.com/eliottcassidy2000/math/commit/674993a03e5af68ad3e0dd972e185afaf66c24ae) begins \(470452653208880\ldots\) and has 1148 digits. The integer replay compares the bound at \(k=131\) directly to that leading-digit lower bracket.

To gain one more deletion, pair the deleted positions \((1,2),(3,4),\ldots\) in their recorded order. If the gap inside one pair is empty, its two vertices are consecutive and must have the correct directed arc. For a fixed gap assignment hitting \(z\) such empty paired gaps there are at most \(k!2^{-z}\) orders, by the disjoint swaps of those position pairs. Put \(m=\lfloor k/2\rfloor\). Expanding each empty-gap discount as \(1-\tfrac12 1_{\rm empty}\) yields the exact upper bound
\[
 H\le k!\sum_{j=0}^{m}(-1/2)^j {m\choose j}(k+1-j)^{N-k}.
\]
At \(N=567,k=132\), its leading coefficient is \(2.35855\ldots\cdot10^{1147}\), also below the target. Any smaller deletion set could be padded to 132. Hence the required feedback vertex number is at least 133. This does not claim that any compatible count is realized at 567.

For every fixed \(k\ge1\), the upper bound is asymptotically sharp even among strong tournaments. Split the core into early and late halves; every deleted vertex beats every early vertex and loses to every late vertex. For any order of the deleted vertices, an assignment that puts at least one early and one late vertex in every gap gives a valid Hamilton path, regardless of the tournament on the deleted vertices. Among uniform independent gap assignments, the excluded fraction is at most
\[
 (k+1)\left[(1-1/(k+1))^{\lfloor n/2\rfloor}+
 (1-1/(k+1))^{\lceil n/2\rceil}\right].
\]
The construction is strong: each of the deleted vertices reaches and is reached by every core vertex, via the early or late half if necessary. Thus the bound is also sharp up to relative \(o(1)\) for growing \(k\) whenever the displayed error tends to zero.

## 2. Exact one-apex count

For one added vertex, write \(b_i=1\) if it beats core vertex \(i\), and \(b_i=0\) otherwise. For \(n\ge2\) the tournament is strong iff \(b_1=1,\ b_n=0\): these conditions give the spanning cycle through the ordered core, and if either fails the corresponding endpoint is a source or a sink.

A path consists of an increasing subset before the apex and an increasing complementary subset after it. If the former ends at \(j\) and the latter starts at \(i<j\), we require \(b_i=1,\ b_j=0\). Each of the \(j-i-1\) core vertices between these endpoints can choose its side freely. If instead \(j<i\), the subsets are the initial and terminal intervals, the two endpoints are consecutive, and the bits are \(01\). Empty endpoint blocks give the boundary terms \(b_1\) and \(1-b_n\). Since the number of \(01\) transitions plus these two boundary terms equals one plus the number \(D_{10}(b)\) of \(10\) transitions, the exact formula is
\[
 H(b)=1+D_{10}(b)+\sum_{i<j} b_i(1-b_j)2^{j-i-1}.
\]

Swapping an adjacent \(01\) to \(10\) strictly increases \(H\), in fact by at least two. The weighted sum gains one for the new central inversion. Each prior 1 and later 0 contributes an additional positive gain from shifting its partner one position farther away. The central transition contributes another one, and either transition lost at a neighbor is paid for by the corresponding prior-1 or later-0 gain. Thus a fixed pair of bit counts has its maximum at all 1s followed by all 0s. Among strong words with fixed counts, the minimum is the reverse-sorted *interior* with endpoints fixed.

Write \(m,\ell\) for the numbers of 1s and 0s. At the maximum, direct summation gives \(2^n-2^m-2^\ell+3\). At the minimum, when \(m,\ell\ge2\), the word \(1\,0^{\ell-1}1^{m-1}0\) has count \((2^{m-1}+1)(2^{\ell-1}+1)\). If \(m=1\) or \(\ell=1\) the count is \(2^{n-1}+1\). Balancing the bit counts therefore gives the sharp range for strong one-apex tournaments, for \(n\ge4\):
\[
 (2^{\lfloor n/2\rfloor-1}+1)(2^{\lceil n/2\rceil-1}+1)
 \le H\le 2^n-2^{\lfloor n/2\rfloor}-2^{\lceil n/2\rceil}+3 .
\]
Both ends are attained. This is a range bound, not a claim that every odd value in it occurs. Already the upper bound \(2^n\) excludes a one-apex realization of the same Collatz address below order 3814.

## 3. The random count is a product of two binary readings

Take a uniformly random strong word, i.e. keep \(b_1=1,b_n=0\) and choose the interior bits independently and fairly. Let \(X_n=.b_1\cdots b_n\) and \(Y_n=.(1-b_n)\cdots(1-b_1)\) be binary fractions. On multiplying them,
\[
 2^nX_nY_n=\sum_{i,j} b_i(1-b_j)2^{j-i-1}.
\]
The terms \(j=i\) vanish and those \(j<i\) total \(O(n)\), by summing a geometric tail for each \(i\). Thus \(H/2^n=X_nY_n+O(n2^{-n})\).

Truncate each reading after \(\lfloor n/2\rfloor\) digits. These two truncated readings use disjoint sets of fair bits. Completing them by independent fair tails couples their product to \(UV\) with deterministic error \(O(2^{-\lfloor n/2\rfloor})\), where \(U,V\) are independent uniform on \([1/2,1]\). The limiting product has density
\[
 f(x)=
 \begin{cases}
 4\log(4x),&1/4\le x\le1/2,\\
 -4\log x,&1/2\le x\le1,\\
 0,&\text{otherwise},
 \end{cases}
\]
obtained by integrating \(4/u\) over the eligible first factor. The density is bounded, so the deterministic coupling error gives the same \(O(2^{-\lfloor n/2\rfloor})\) Kolmogorov error. The forward and reverse words are not independent, but their leading halves are: the product law uses exactly that separation.

## Exact replay for the binary count and the address obstruction

```js
function dp(word){
 const n=word.length+1,N=1<<n,a=Array.from({length:n},()=>Array(n).fill(false));
 for(let i=0;i<n-1;i++){for(let j=i+1;j<n-1;j++)a[i][j]=true;if(word[i])a[n-1][i]=true;else a[i][n-1]=true;}
 const h=Array.from({length:N},()=>new Int32Array(n));
 for(let i=0;i<n;i++) h[1<<i][i]=1;
 for(let m=1;m<N;m++)for(let i=0;i<n;i++)if(h[m][i])for(let j=0;j<n;j++)if(!(m>>j&1)&&a[i][j])h[m|1<<j][j]+=h[m][i];
 return h[N-1].reduce((a,b)=>a+b,0);
}
function formula(word){let h=1,P=0,last=0;for(const b of word){if(!b)h+=P+last;P=2*P+b;last=b;}return h;}
const outcome=[];
for(let n=2;n<=8;n++){
 let lo=Infinity,hi=0;
 for(let k=0;k<2**n;k++){
  const w=Array.from({length:n},(_,j)=>(k>>(n-1-j))&1);
  const h=dp(w);
  if(h!==formula(w))throw Error("path count");
  if(w[0]&&!w[n-1]){lo=Math.min(lo,h);hi=Math.max(hi,h);}
 }
 outcome.push([n,lo,hi]);
}
if(JSON.stringify(outcome)!=='[[2,3,3],[3,5,5],[4,9,11],[5,15,23],[6,25,51],[7,45,107],[8,81,227]]')
 throw Error("extrema");
let f=1n;for(let i=2n;i<=131n;i++)f*=i;
const target=470452653208880n*10n**1133n;
if(f*132n**436n>=target||2n**3812n>=target)throw Error("address cap");
const pairedCap = function cap(n,k){let M=BigInt(k+1),m=Math.floor(k/2),F=1n;for(let i=2n;i<=k;i++)F*=i;let t=0n,c=1n;
for(let i=0;i<=m;i++){let a=c*(1n<<BigInt(m-i))*(M-BigInt(i))**BigInt(n-k);t+=i%2?-a:a;c=c*BigInt(m-i)/BigInt(i+1);}
return [F*t,1n<<BigInt(m)];};
const [numerator,denominator]=pairedCap(567,132);
if(numerator>=target*denominator)throw Error("paired address cap");
```
