# Erdős #40: two parity checks separate optimal mean from optimal peak

**PROVED (binary CRT address model).** We minimize the collision energy over *all* length-\(n\) binary linear codes with two independent check equations, and classify the minimum-peak codes. For every \(n\ge7\) an energy-minimizing code has exactly **twice** the best possible peak. Overlapping the two checks improves the exponentially small energy correction, but increases worst-case multiplicity. This does not settle [Erdős #40](https://www.erdosproblems.com/40) for general integers.

Use two symbols per coprime CRT period with their three unordered pair sums distinct, as in the [shortening and swap-energy lemma](erdos40_overlap_swap_energy_and_linear_address_codes_erdos_20261211.md). For a code \(V=\ker H\) and a difference \(z\in V\) the ordered modular fibre is \(2^{\dim V_{\operatorname{supp}z}}\). Put \(J(V)=\#\{(u,v)\in V^2:\operatorname{supp}u\cap\operatorname{supp}v=\varnothing\}\), the disjointness evaluation of the [joint weight enumerator](https://www.sciencedirect.com/science/article/pii/S0166218X18305791). The uniform modular collision probability is \(J(V)/|V|^3\), and no other probability law on that support lowers it. For fixed length and codimension it suffices to minimize \(J\). Equivalently minimize the mean fibre size \(J(V)/|V|\) under a pair of uniform ordered addresses.

## 1. Exact rank-two count

Let \(z_0\) count zero columns of \(H\); the three nonzero columns of \(\mathbf F_2^2\) have counts \(a_1,a_2,a_3\), with at least two positive. Put \(m=n-z_0\). Then
\[
 16J(V)=3^{z_0}\left[3^m+
 \sum_{i=1}^3(2+(-1)^{m-a_i})3^{a_i}
 +2\sum_{i=1}^3(-1)^{a_i}\right]. \tag{1}
\]
Indeed each coordinate of a disjoint pair can be 00, 10, or 01. Impose both zero syndromes by Fourier averaging over dual vectors \(\alpha,\gamma\in\mathbf F_2^2\). Each column \(h\) contributes \(1+(-1)^{\alpha\cdot h}+(-1)^{\gamma\cdot h}\). Both dual vectors zero give \(3^m\) after factoring out \(3^{z_0}\); exactly one zero gives twice the sum of \(3^{a_i}\). A nonzero equal pair gives the same \(3^{a_i}\) times \((-1)^{m-a_i}\). For independent dual vectors, exactly one nonzero column type pairs to 1 with both, giving the last term after accounting for the two orders. This is different from fixing marginal biases and optimizing general probability laws on a binary group: the constraint here is the entire two-check support, and the arithmetic moduli can all be odd.

## 2. Minimum energy and every minimizing shape

Let \(r\) count \(a_i\) with parity equal to \(m\), and form \(t_i=a_i+1_{a_i\equiv m\bmod2}\). Necessarily \(r=1\) or \(3\); all \(t_i\) have parity opposite to \(m\) and sum to \(m+r\). The sum of the three exponential terms in (1) is now \(\sum_i3^{t_i}\). The final term in brackets is \((4r-6)(-1)^m\).

With \(r=1\) fixed, minimize the sum by balancing the three exponents within 2: if two differ by at least 4, transfer 2 from the larger to the smaller to strictly decrease the sum. The balanced triple is feasible: for even \(m\ge2\) the odd exponents are at least one and decrementing one leaves at least two positive counts; for odd \(m\ge3\) decrement one positive even exponent, and again at least two counts stay positive. For \(r=3\) the sum of exponents grows by 2. The unrestricted balanced minimum thus increases by at least 24 when \(m\) is even, and the constant term increases by eight as well. When \(m\) is odd the increase of the exponential part is at least eight, compensating the constant term's decrease of eight; it is strictly greater than eight for \(m\ge5\), where the smallest balanced exponent at \(r=1\) is at least two. The only tie at odd \(m=3\) is realized by both count patterns \((1,1,1)\) and \((0,1,2)\) up to permutation.

Write \(U_m=\sum 3^{t_i}-2(-1)^m\) for the balanced \(r=1\) choice. At fixed \(m\), the minimum is
\[
 J_{\rm min}(n,m)=(3^n/16)(1+3^{-m}U_m).
\]
There is no hidden benefit from leaving zero columns: \(3^{-m}U_m\) strictly decreases for \(m\ge3\), with just equality between \(m=2\) and 3. For an explicit verification, at \(m=6j+i\) with \(i=2,3,4,5,6,7\), respectively, the values of \(U_m\) are
\[
 9\cdot9^j-2,\quad 19\cdot9^j+2,\quad 33\cdot9^j-2,\quad
 27\cdot9^j+2,\quad 57\cdot9^j-2,\quad 99\cdot9^j+2 .
\]
These are obtained by the balanced triple rule; comparison of \(3U_m\) with \(U_{m+1}\) gives precisely the asserted strictness. Thus for \(n\ge4\) all minimizers have no zero columns, \(r=1\), and the balanced exponents just described. Conversely every such shape minimizes. At lengths 2 and 3 all rank-two shapes tie. For example at \(n=8\) the optimal nonzero counts are \((2,3,3)\) up to permutation.

## 3. Classify and optimize the peak-constrained side

For \(n\ge6\) the minimum peak is \(2^{n-4}\). A representative is two disjoint odd parity checks of size three and \(n-6\) free coordinates. In fact **these generalize to all peak minimizers**: up to check-basis change, the checks must be disjoint, of odd sizes \(h_1,h_2\ge3\), with the other coordinates free.

To prove the classification, let \(s=\sum_i h_i^{\rm col}\) denote the sum of all columns of \(H\). For a difference word \(z\), the complement \(T\) of its support must have column sum \(s\), and the log fibre is \(n-|T|-\operatorname{rank}(H_{[n]\setminus T})\). If \(s=0\), the all-ones difference forces a peak of \(2^{n-2}\). If \(s\ne0\) occurs as a column, taking this singleton as \(T\) forces at least \(2^{n-3}\). For the smaller peak, only the other two nonzero types can occur; rank two forces both, and their counts must be odd so that their sum is \(s\). In their basis these are disjoint parity checks. If one has length one, choose \(T\) with one position in each class and the remaining check rank is at most one, also too large a fibre. For both odd lengths at least three, each parity block of length \(h_j\) has log peak \(h_j-2\), and free bits contribute one each: the log peak is \(n-4\), proving both directions.

The best mean within this peak-minimal family is explicit. Use \(h_1+h_2=2\lfloor n/2\rfloor\), with odd \(h_j\ge3\) as equal as possible. By the one-check formula, the mean is
\[
 (3/2)^n\,\frac{(1+3^{-h_1})(1+3^{-h_2})}{4}.
\]
Extending either odd length by two improves the correction whenever two free coordinates are available. At fixed sum the product term \(3^{-h_1-h_2}\) is fixed and balancing decreases the other terms. Relative to \((3/2)^n/4\), the excess is \(\Theta(3^{-n/2})\). In contrast the unrestricted energy optimum from (1) has excess \(\Theta(3^{-2n/3})\). The exponential saving is in the *correction*, not the leading factor.

For \(n\ge7\) every balanced minimizer of section 2 uses all three types and has \(s\) equal to the unique type whose count has the parity of \(n\). Removing one such column leaves rank two (the other two types are still present). The corresponding difference has log fibre \(n-3\). No difference has larger log fibre: a one-column complement leaves rank two, and larger complements leave rank at least one if the support is nonempty, since there are no zero columns. Thus the mean optimizer has exactly double the minimum peak, not merely a possible excess. This is a structural obstruction to selecting a CRT construction by its second moment alone.

## Replay

The following exact JavaScript checks 66,690 sorted inventories through length 52, all predicted optimizer shapes, and the balanced odd peak-constrained optimum. It independently runs two-syndrome state DP on 190 small inventories and enumerates 4,533,997 ordered pairs of codewords (length at most ten) to check disjointness counts and 170 peak classifications. It does not model arbitrary code-free integer sets.

```js
const ck=x=>{if(!x)throw Error("replay mismatch");};
const P=[1n];for(let i=0;i<55;i++)P.push(3n*P.at(-1));
const s=i=>i%2?-1n:1n;
const form=(z,a,b,c)=>{
 const m=a+b+c,B=[a,b,c];
 return P[z]*(P[m]+B.reduce((v,x)=>v+(2n+s(m-x))*P[x]+2n*s(x),0n))/16n;
};
const minJ=n=>{
 const p=n%2?0:1,W=(n+1-3*p)/2,b=Math.floor(W/3),r=W%3;
 return (P[n]+(3n-BigInt(r))*P[p+2*b]+BigInt(r)*P[p+2*b+2]-2n*s(n))/16n;
};
const pop=x=>{let d=0;for(;x;x&=x-1)d++;return d;};
let inventories=0, DP=0, wordPairs=0, peaks=0;
for(let n=2;n<=52;n++){
 let best=null,minAt=0,peakOptimal=null;
 for(let a=0;a<=n;a++)for(let b=a;b<=n-a;b++)for(let c=b;c<=n-a-b;c++){
  if(!b)continue;
  const z=n-a-b-c,js=form(z,a,b,c); inventories++;
  const expected=n===3||(
   z===0&&[a,b,c].filter(x=>x%2===n%2).length===1&&
   (c+Number(c%2===n%2))-(a+Number(a%2===n%2))<=2);
  ck((js===minJ(n))===expected);
  if(best===null||js<best){best=js;minAt=0;}
  if(js===best)minAt++;
  if(n>=6&&a===0&&b>=3&&b%2&&c%2)if(peakOptimal===null||js<peakOptimal)peakOptimal=js;
  if(n<=10){
   const H=[...Array(z).fill(0),...Array(a).fill(1),...Array(b).fill(2),...Array(c).fill(3)];
   let T=Array(16).fill(0n);T[0]=1n;
   for(const d of H){const U=Array(16).fill(0n);for(let e=0;e<16;e++){
    U[e]+=T[e];U[e^d]+=T[e];U[e^(4*d)]+=T[e];
   }T=U;}
   ck(T[0]===js);DP++;
   const V=[];
   for(let x=0;x<(1<<n);x++) if(!H.reduce((t,h,i)=>t^((x>>i&1)?h:0),0))V.push(x);
   let disj=0,max=0;
   for(const x of V){
    for(const y of V){if(!(x&y))disj++;wordPairs++;}
    let count=0;
    for(const y of V)if((x&y)===y)count++;
    max=Math.max(count,max);
   }
   ck(BigInt(disj)===js);
   if(n>=6){ck((max===2**(n-4))===(a===0&&b>=3&&b%2===1&&c%2===1));peaks++;}
   if(n>=7&&js===minJ(n))ck(max===2**(n-3));
  }
 }
 ck(best===minJ(n)&&minAt>0);
 if(n>=6){
  const t=n-(n%2), h=(Math.floor(t/4)*2)+(t%4===0?-1:1);
  ck(peakOptimal===form(n-t,0,h,t-h));
 }
}
console.log({inventories,DP,wordPairs,peaks});
```
