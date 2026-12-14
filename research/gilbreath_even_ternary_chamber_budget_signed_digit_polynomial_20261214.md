# A signed digit filter improves the even-ternary read lower bound

For the physical decision problem at modulus \(3^{2a}\), the number of reads at depth \(r\ge3\), even adaptively, is at least
\[
 r+\max\!\left\{\left\lceil\frac{r-1}{8}\right\rceil,
                  \left\lceil\frac{r-2}{7}\right\rceil\right\}.
\]
The second term is new relative to the [zero-sum bound and exact banks through nine](./gilbreath_even_ternary_power_chamber_query_exact_depth_nine_20261214.md). At depth 17 it requires 20 reads rather than 19. This does not give the optimum at depth ten or at larger depths.

## Price both acceptable residues with opposite signs

Scale to mod 9 as in the earlier proof and follow the all-one transcript, orienting every row to make its first coefficient one. Rank \(r\) mod 3 is necessary: otherwise \(e_1+3v\) for a nonzero rank-kernel vector gives a nonendpoint primitive survivor. Choose \(r\) independent rows anywhere on the transcript. Their raw outputs range over a binary sign cube, parametrized by bits \(\epsilon_i\) with raw reads \(1-2\epsilon_i\). Each of the \(k\) extra rows, written in that invertible basis, has sum of coefficients 1, so its raw read is \(1-2S(\epsilon)\) for an additive subset sum \(S\) mod 9. Its squared read is one exactly when \(S\in\{0,1\}\) mod 9.

For a nonnegative representative of this sum, put \(\alpha=S\bmod3\) and \(\beta=\binom{S}{3}\bmod3\). These are its first two ternary digits. The signed test
\[
 F(S)=(1+\alpha)(1-\beta^2)
\]
is \(+1\) on the acceptable residue 0, \(-1\) on residue 1, and zero elsewhere. Crucially its degree on the binary sign cube is at most **seven**. The digit \(\alpha\) is linear and \(\beta\) has degree at most three: in \(\mathbf F_3[T]\) extract the coefficient of \(T^3\) from
\[
 (1+T)^{\sum u_i\epsilon_i}
   =\prod_i\big[1+\epsilon_i((1+T)^{u_i}-1)\big],
 \qquad 0\le u_i\le8.
\]
Every use of a bit in that product costs at least one degree in \(T\). Treating both acceptable residues with the same unsigned coefficient instead uses degree eight.

The product of the \(k\) filters is nonzero on exactly the four corners coming from the two signed endpoint axes: every other primitive input on that transcript is rejected, by the earlier universal-agreement classification. A nonzero polynomial of degree at most \(d\) on a binary cube of dimension \(r\) has at least \(2^{r-d}\) nonzero values. For a short proof, multilinearize and induct on a variable in a top monomial: wherever the nonzero discrete derivative survives, at least one of that coordinate's two fibers survives. Thus \(7k\ge r-2\). The proof applies to an adaptive transcript as well as to a fixed bank because every survivor follows that same transcript.

## The digit mechanism in general

For an odd \(p\) and a modulus \(p^h\), the analogous \(+1,-1\) filter on residues \(0,1\) has Boolean-cube degree at most \(p^h-2\). Its low-digit polynomial is \(\mathbf1_{\alpha=0}-\mathbf1_{\alpha=1}\), whose top coefficient cancels so its degree is at most \(p-2\). Each higher digit must be zero, giving a factor of degree at most \((p-1)p^j\), by extracting \(T^{p^j}\) and using Lucas. Summing the degree budgets gives \(p^h-2\). At mod 3 this recovers the familiar degree-one signed test, while mod 9 spends seven, not eight. Any application at another place still requires a separate proof that the endpoint transcript has only the four good inputs.

The atlas's prime-budget entry motivates retaining the local digit where a count changes; the optimal ternary sampler distinguishes the tested square from a raw sign; and the CRT support example cautions against treating low and high digits as independently preservable. The replay checks the degree calculation (including degree-seven saturation) on 1,800 Boolean subset-sum functions, not a new upper-bound physical bank.

~~~js
function replay(){let trials=0, top=0; const f=n=>(n%9===0?1:n%9===1?2:0), mod=x=>(x%3+3)%3;
for(let s=1;s<=12;s++)for(let j=0;j<150;j++){let u=Array.from({length:s},(_,i)=>(i*17+j*11+i*j*7+j*j)%9), v=Array.from({length:1<<s},(_,m)=>f(u.reduce((a,k,i)=>a+((m>>i&1)?k:0),0)));for(let i=0;i<s;i++)for(let m=0;m<v.length;m++)if(m>>i&1)v[m]=mod(v[m]-v[m^(1<<i)]);for(let m=0;m<v.length;m++)if(v[m])top=Math.max(top,m.toString(2).replace(/0/g,"").length);trials++;}
if(top!==7)throw Error([trials,top]);return {trials,top};}
console.log(replay());
~~~
