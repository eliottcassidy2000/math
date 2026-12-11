# Dyadic stripping and the exact ternary cover-distance clock

December 11, 2026. In the [sharp fixed-repeat envelope](gauss_parity_cover_sharp_recurrence_distance_envelope_20261211.md), \(\delta_w(k)\) is the minimum weight of a nonzero binary cyclic row of length \(k\) whose shift annihilator has degree at most \(w\) and no root 1. It determines the sharp universal distance \(\min(d,\delta_w(k))\) of full-rank covers, and the sharpness construction is injective on every cover. While the [uniform-in-\(k\) density cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796986077430089) gives the worst possible slope, the following computes the exact answer for a specified cover after removing its even part.

For odd \(n\), \(a\ge0\), and \(w\ge0\),
\[
\boxed{\delta_w(2^a n)=\min_{0\le j\le a}\ 2^{a-j}\,\delta_{\lfloor w/2^j\rfloor}(n).}
\]
So for every \(k\), a lightest admissible row can be chosen as a tensor of an odd-cycle row with a single residue class on the dyadic factor. No mixture of different generalized eigenspace depths can improve this choice. The classical code-by-code distance reduction is due to [Castagnoli, Massey, Schoeller and von Seemann](https://www.isiweb.ee.ethz.ch/papers/arch/gcasta-mass-inspec-1991-1.pdf); the displayed optimization eliminates all non-dyadic split budgets when the resource is annihilator degree. Below is a direct binary proof.

## Splitting the two clocks

Write \(L=2^a\). Index the \(Ln\) cyclic coordinates by the Chinese remainder bijection with \(\mathbb Z/L\times\mathbb Z/n\), so one shift acts simultaneously by \(x\) and \(y\). Express a row as
\[
U=\sum_{t=0}^{L-1}(x+1)^t U_t(y),\qquad
U_t\in \mathbf F_2[y]/(y^n-1).
\]
This expression uses the relations \(x^L=1,\ y^n=1\). Let \(t_0\) be the least index with nonzero \(U_{t_0}\).

The following calculation tracks the exact degree cost. As \(n\) is odd, \(y^n-1\) has simple roots. Over a splitting field, evaluate \(y\) at a root \(\alpha\) and let \(g_\alpha\) be its minimal polynomial over \(\mathbf F_2\). Then \(g_\alpha(x\alpha)\) is a unit times \(x+1\), because its derivative at \(x=1\) is nonzero. All other monic irreducibles evaluated at \(x\alpha\) are units. Thus if \(U(x,\alpha)\) has \((x+1)\)-valuation \(t\), its annihilator requires exponent \(L-t\) at \(g_\alpha\); if it is zero, it pays nothing. In particular the root-1 exclusion is exactly the vanishing of \(U(x,1)\). Each irreducible supported by \(U_{t_0}\) consumes at least \(L-t_0\) copies in the annihilator of \(U\). Therefore \(U_{t_0}\) is an admissible odd row of degree at most \(\lfloor w/(L-t_0)\rfloor\).

For each ordinary \(y\)-coordinate where \(U_{t_0}\) is 1, the corresponding binary polynomial in \(x\) has exact valuation \(t_0\) and weight at least \(2^{\operatorname{popcount}(t_0)}\). The weight lemma follows by writing \(P=A+x^{L/2}B=(A+B)+(x+1)^{L/2}B\) with \(A,B\) of degree below \(L/2\). If \(A+B\ne0\), the valuation is that of \(A+B\) and the weight of \(P\) is at least that of \(A+B\). If \(A=B\), the weight doubles and the valuation rises by \(L/2\). Induct on \(a\).

We obtain
\[
\operatorname{wt}(U)\ge 2^{\operatorname{popcount}(t_0)}
                  \delta_{\lfloor w/(L-t_0)\rfloor}(n).
\]
Conversely the tensor \((x+1)^t V(y)\), where \(V\) minimizes the odd problem at degree budget \(\lfloor w/(L-t)\rfloor\), attains the term for each eligible \(t\), by the same degree calculation and the exact binomial weight. In the minimum write \(J=L-t\). The price factor is \(2^{a-\operatorname{popcount}(J-1)}\). If \(j=\operatorname{popcount}(J-1)\), then \(2^j\le J\). Replacing \(J\) by \(2^j\) leaves the price factor unchanged and only increases the odd degree budget. This proves the formula and gives the claimed pure tensor extremizer.

## Closed form on a dyadic times prime-power cover

Let \(\ell\) be an odd prime such that 2 generates the units modulo \(\ell^b\). Each cyclotomic polynomial of order \(\ell^v\), \(1\le v\le b\), is irreducible over \(\mathbf F_2\), with degree \(\varphi(\ell^v)\). At odd length \(\ell^b\), a row of allowed degree can therefore have period at most the largest \(\ell^v\) with \(\varphi(\ell^v)\le w\). Within each period its weight is nonzero and even, since the factor \(z+1\) is absent. Two pulses separated by \(\ell^{v-1}\) at period \(\ell^v\) achieve weight 2 with annihilator of degree \(\ell^v-\ell^{v-1}\), by the gcd \(\gcd(1+z^{\ell^{v-1}},1+z^{\ell^v})\). Repeating these pulses reaches the odd lower bound.

Combining the two steps, for \(k=2^a\ell^b\) the exact answer is
\[
\boxed{\displaystyle
\delta_w(k)=\frac{2k}{\max\{2^j\ell^v:\ 0\le j\le a,\ 1\le v\le b,\
                                   2^j\varphi(\ell^v)\le w\}}}
\]
with \(+\infty\) when the set is empty. In particular this holds for **all** \(2^a3^b\) because the order of 2 modulo \(3^b\) is \(2\cdot3^{b-1}\): \(v_3(4^{3^i}-1)=i+1\) by cubing a number congruent to 1 modulo 3. In this family one simply chooses the largest divisor of \(k\) divisible by 3 and at most \(3w/2\). For example, at memory six an 18-cover can exploit the nine-cycle and pays four, whereas on a 12-cover the largest affordable divisor divisible by three is six and the cost is also four. The uniform nine-cycle cutoff alone cannot tell them apart.

The proof is about the restricted linear-read cover, not the underlying Collatz iteration. It identifies one exact sense in which powers of two change a ternary clock: they buy extra root multiplicity and may thin the active coordinates, rather than supplying a new odd resonance.

## Independent exact replay

Enumerate 2,097,130 nonzero cyclic binary words through length 20. Compute each literal annihilator as \((1+z^k)/\gcd(1+z^k,U)\), and compare all 230 budgets with the dyadic formula, including 53 dyadic–ternary comparisons.

~~~js
const deg=f=>31-Math.clz32(f);
function wt(a){let w=0;for(;a;a&=a-1)w++;return w;}
function div(a,b){let q=0;for(let d=deg(b);a&&deg(a)>=d;){const s=deg(a)-d;q^=1<<s;a^=b<<s;}return [q,a];}
function gcd(a,b){while(b){const r=div(a,b)[1];a=b;b=r;}return a;}
function check(ok){if(!ok)throw Error("exact check failed");}
const V=[null];let words=0,folds=0,ternary=0;
for(let k=1;k<=20;k++){
 const M=(1<<k)|1,B=Array(k+1).fill(Infinity);
 for(let u=1;u<1<<k;u++){
  const f=div(M,gcd(M,u))[0],w=deg(f);
  if(wt(f)&1)B[w]=Math.min(B[w],wt(u));
  words++;
 }
 for(let w=1;w<=k;w++)B[w]=Math.min(B[w],B[w-1]);
 V[k]=B;
}
const read=(k,w)=>V[k][Math.min(k,w)];
for(let k=1;k<=20;k++){
 let n=k,a=0;while(!(n&1)){n>>=1;a++;}
 let b=0,z=n;while(z%3===0){z/=3;b++;}
 for(let w=0;w<=k;w++){
  let v=Infinity;
  for(let j=0;j<=a;j++)v=Math.min(v,2**(a-j)*read(n,Math.floor(w/2**j)));
  check(v===read(k,w));folds++;
  if(z===1&&b>0){
   let best=0;
   for(let i=0;i<=a;i++)for(let j=1;j<=b;j++){
    if(2**(i+1)*3**(j-1)<=w)best=Math.max(best,2**i*3**j);
   }
   check(read(k,w)===(best?2*k/best:Infinity));ternary++;
  }
 }
}
console.log({words,folds,ternary});
~~~
