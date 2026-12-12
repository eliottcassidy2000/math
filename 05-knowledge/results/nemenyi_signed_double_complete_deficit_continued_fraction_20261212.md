# The full signed-double triangle deficit series is a continued fraction

The [low-defect counts](https://github.com/eliottcassidy2000/math/commit/8ba6a98f622d6c39f4430bb8153549d36eea29a2) extend to **every deficit and every base order** on a transitive base. The two edge-parity sectors produce different coefficients: squares for odd base order and triangular numbers for even order. The first corrections sharpen both dilute-edge expansions.

Let \(c\) be the number of cyclic triangles of the switched transitive base, and \(M_n\) its maximum. Count **labelled** inside sign words. For odd \(n\), let \(j=M_n-c\). For \(n=2r\), let \(j=(M_n-c)/2\); odd raw deficits are absent. Define the formal series
\[
 E_{\rm o}=x+\frac{x^2 z}{1-\dfrac{x^2 z^4}{1-\dfrac{x^2 z^9}{1-\cdots}}},
 \qquad
 E_{\rm e}=\frac{2x}{1-\dfrac{x z}{1-\dfrac{x z^3}{1-\dfrac{x z^6}{1-\cdots}}}}.
\]
Then the exact count at deficit \(j\) is
\[
 \begin{cases}
 2n [x^n z^j]\,(-\log(1-E_{\rm o})), & n\ {\rm odd},\\
 2r [x^r z^j]\,(-\log(1-E_{\rm e})), & n=2r .
 \end{cases}
\]
The fractions are purely formal: for any coefficient, only finitely many heights enter.

## 1. Fold at height zero

Use the anti-periodic walk \(y_i=S_i-S_n/2\), with increments \(\pm1\) and \(y_n=-y_0\), from the signed-base triangle ledger. The score is a fixed constant minus \(\tfrac12\sum_{i=0}^{n-1}y_i^2\); the walks are in bijection with their increments.

For odd \(n\), put \(h_i=|y_i|-1/2\). Its increments are up or down one, except that \(0\to0\) is allowed. Its deficit contribution is \(T_{h_i}=h_i(h_i+1)/2\). Any cyclic height sequence of odd length has an odd number of zero loops, because all nonloop steps occur in balanced up/down numbers. The sign must flip at each zero loop and nowhere else. Thus it has exactly two signed lifts, both anti-periodic, and necessarily has a zero height.

For even \(n=2r\), put \(h_i=|y_i|\). It has no loops, and the walk alternates parity; subtract the unavoidable one at each odd site from the squared energy. In units of two lost triangles the height cost is \(F(h)=\lfloor h^2/4\rfloor\). The anti-periodic signed walk must visit zero, since a nonzero integer walk cannot flip sign in one step. Independently choose either sign for each excursion from zero to its next zero. This gives \(2^d\) lifts of an absolute sequence with \(d\) such excursions. The seam causes no additional restriction: first root at a zero and then rotate the anti-periodic sequence to the desired time label.

## 2. Excursions and cyclic rooting

A path from zero to its next zero is either the odd-sector zero loop (weight \(x\)) or a positive excursion. Give each departed site its deficit weight \(z^{T_h}\) or \(z^{F(h)}\). Decompose an excursion into its outer up/down edge and its interior list of first returns one height up. In the odd sector the paired edge between \(h\) and \(h+1\) contributes \(x^2z^{T_h+T_{h+1}}=x^2z^{(h+1)^2}\). In the even sector \(x\) measures one pair of steps, and the paired weight is \(xz^{F(h)+F(h+1)}=xz^{T_{h+1}}\). The factor two in \(E_{\rm e}\) chooses the excursion sign. Summing the geometric list at every level gives the displayed continued fractions.

A cyclic absolute sequence of length \(n\) with \(d\) zero visits is counted by \(E^d\) when its time origin is a zero. Double count labeled sequences with a distinguished zero: \(d\) choices on each unrooted-at-zero labeled sequence, or \(n\) choices of the distinguished time followed by the zero-start sequence. This multiplies by \(n/d\), *including for periodic sequences*. Summation over \(d\) is \(-\log(1-E)\). In the even sector use coefficient \(x^r\) but \(n=2r\) choices of the labeled time. The odd sector has the additional two global sign choices. This proves both counts without any aperiodicity assumption.

## 3. Next rare-edge terms

On odd \(n\) the elementary excited excursion is \(0,1,0\), of length two and cost one. The next is \(0,1,2,1,0\), of length four and cost five. The next new one is \(0,1,2,1,2,1,0\), of length six and cost nine. Thus for \(n>2j\) and \(5\le j\le8\), the exact count is
\[
 2\frac{n}{n-j}\binom{n-j}{j}+2n\binom{n-j+1}{j-5}.
\]
At \(j=9\) add \(2n\) to this expression. Indeed the first correction is the term linear in \(x^4 z^5\) in the log series with the background \(x+x^2z\). For fixed \(j\ge5\) the remaining error after this correction is \(O_j(n^{j-8})\): two cost-five excursions or one of cost at least nine use at least eight fewer nonzero-cost excursions than all elementary ones. For fixed \(j\) there are finitely many excursion shapes, and distributing the zero loops and choosing the root gives at most one power of \(n\) per excited excursion.

In the even sector, for fixed \(j\ge4\) and \(r>j\), the exact leading interaction term beyond the ground-height model is
\[
 2^{r-j+3}\,r\binom{r-2}{j-4}.
\]
Add it to \(2^{r-j+1}\binom rj\). A single elevated odd slot of height \(\pm3\) costs two extra units and requires its two neighboring even slots to be nonzero. There are \(r\) choices of that link, with \(j-4\) other occupied even slots; the sign and zero-slot factors are unchanged from the low-defect proof. All remaining configurations have at most \(j-4\) occupied even slots: at least two elevated odd slots are required if there is any larger even height, and two elevated odd slots cost four extra units. Thus the residual error is \(O_j(2^r r^{j-4})\). These two terms are exact at \(j=4,5,6\), since two elevated links require at least three occupied even slots, hence total cost at least seven.

This counts the triangle statistic detected by the five- and six-decks, not the multiplicity of full unmarked decks or a conditioned Smith census.

## Exact replay (Node.js)

The dynamic first-return expansion and rooting formula are compared against every inside word through order 16 (131,070 words), plus 140 coefficient identities at the odd rare edge.

```js
function coeff(n,J){
 const odd=n%2,unit=odd?1n:2n, w=h=>odd?h*(h+1)/2:Math.floor(h*h/4);
 const E=Array.from({length:n+1},()=>Array(J+1).fill(0n));
 if(odd)E[1][0]=1n;
 let S=new Map([[J+1,1n]]);
 for(let t=1;t<n;t++){
  const T=new Map;
  for(const [key,c] of S){
   const h=Math.floor(key/(J+1)),j=key%(J+1)+w(h);
   if(j>J)continue;
   for(let a of [h-1,h+1]){
    if(!a){E[t+1][j]+=unit*c;continue;}
    if(a>n-t-1)continue;
    const k=a*(J+1)+j;T.set(k,(T.get(k)||0n)+c);
   }
  }
  S=T;
 }
 const terms=E.flatMap((row,t)=>row.flatMap((v,j)=>v?[[t,j,v]]:[]));
 let A=new Map([[0,1n]]);const R=Array(J+1).fill(0n);
 for(let d=1;d<=n;d++){
  const B=new Map;
  for(const [key,c] of A){
   const t=Math.floor(key/(J+1)),j=key%(J+1);
   for(const [u,v,a] of terms)if(t+u<=n&&j+v<=J){
     const k=(t+u)*(J+1)+j+v;B.set(k,(B.get(k)||0n)+a*c);
   }
  }
  for(let j=0;j<=J;j++){
   const v=BigInt(n)*(B.get(n*(J+1)+j)||0n);
   if(v%BigInt(d))throw Error("rooting division");
   R[j]+=BigInt(odd?2:1)*v/BigInt(d);
  }
  A=B;
 }
 return R;
}
let words=0,identity=0;
for(let n=1;n<=16;n++){
 const J=n*(n*n-(n%2?1:4))/24/(n%2?1:2), C=Array(J+1).fill(0n);
 for(let z=0;z<1<<n;z++){
  let x=0;for(let i=0;i<n;i++)x+=z>>i&1?1:-1;
  x=-x;let E=0;
  for(let i=0;i<n;i++){
   const h=Math.abs(x)/2;
   E+=n%2?(h*h-.25)/2:Math.floor(h*h/4);
   x+=z>>i&1?2:-2;
  }
  C[E]++;words++;
 }
 if(coeff(n,J).some((a,i)=>a!==C[i]))throw Error("distribution "+n);
}
function bin(n,k){let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a;}
for(let n=19;n<=45;n+=2){
 const A=coeff(n,9);
 for(let j=0;j<=9;j++){
  const orig=2n*BigInt(n)*bin(n-j,j)/BigInt(n-j);
  const tall=j>=5?2n*BigInt(n)*bin(n-j+1,j-5):0n;
  if(A[j]!==orig+tall+(j===9?2n*BigInt(n):0n))throw Error("rare edge "+[n,j]);
  identity++;
 }
}
console.log({words,identity});
```
