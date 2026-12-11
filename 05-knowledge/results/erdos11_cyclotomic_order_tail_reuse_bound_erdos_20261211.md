# Erdős #11: Cyclotomic order counting sharpens the reusable-mask ceiling

**PROVED, in the finite-prefix reusable-witness model.** The maximal asymptotic fraction \(C\) of exponent positions maskable by the reusable primes of [Weil's model](weil_erdos11_exponent_prefix_crt_witness_tax_20261211.md) satisfies
\[
 C<31.3852\%.
\]
The previous published ceiling in that model was \(31.44\%\). The improvement comes from an elementary tail bound that applies beyond the enumerated primes. The result permits arbitrary assigned phases at every lifting prime and at the two specified unlifted primes \(1093,3511\); other unlifted primes are not treated as reusable in this model. Precisely, \(C=\lim_{P\to\infty} C(P)\), where \(C(P)\) maximizes the periodic coverage of one residue class per allowed prime through \(P\). It is not a bound on the smallest CRT target and does not resolve [Erdős #11](https://conjectures.io/problems/erdos11-erdos-11).

## 1. A smaller infinite reciprocal-order tail

Let \(d_p=\operatorname{ord}_p(2)\) for odd primes \(p\). We show, for real \(Y\ge10^6\),
\[
 T(Y):=\sum_{p>Y}\frac1{p\,d_p}<\frac{3.9}{\sqrt Y\log Y}.
 \tag{1}
\]
This includes all odd primes, even though the coverage tail only needs lifting primes.

First take integer \(Y\), and write \(N_Y(t)=\#\{Y<p\le2Y:d_p\le t\}\). The product of primes in \((Y,2Y]\) divides \(\binom{2Y}{Y}\le4^Y\), so
\[
 N_Y(t)\le \frac{1.39Y}{\log Y}.
 \tag{2}
\]
For a fixed order \(d\), each counted prime divides \(\Phi_d(2)\): such a prime divides \(2^d-1\), but not \(2^e-1\) for any proper divisor \(e\) of \(d\). The product of the counted primes of order \(d\) is therefore at most \(\Phi_d(2)\). Möbius inversion gives
\[
 \log\Phi_d(2)=\varphi(d)\log 2+
    \sum_{e\mid d}\mu(d/e)\log(1-2^{-e})
 \le \varphi(d)\log2+\log2+2/3,
\]
using \(-\log(1-2^{-e})\le(4/3)2^{-e}\) for \(e\ge2\).

For the totient sum use only primes dividing \(210\):
\[
 \sum_{d\le t}\varphi(d)
 \le \sum_{e\mid210}\mu(e)\frac{\lfloor t/e\rfloor(\lfloor t/e\rfloor+1)}2
 \le \frac{t^2}2\prod_{q\mid210}(1-q^{-2})
       +\frac{t}2\prod_{q\mid210}(1+q^{-1}).
\]
The first inequality follows by summing \(d\prod_{q\mid(d,210)}(1-1/q)\). The second follows from \(|\lfloor u\rfloor(\lfloor u\rfloor+1)-u^2|\le u\) for \(u\ge0\). Hence, rounding both coefficients upward,
\[
 N_Y(t)\le \frac{0.22t^2+2.4t}{\log Y}\qquad(t\ge1).
 \tag{3}
\]
Here and below decimals in inequalities denote exact rationals. For example, use \(\log2<0.694\), \(\prod_{q\mid210}(1+q^{-1})=96/35\), and the displayed cyclotomic error.

The layer-cake identity integrates (3) up to \(D=(5/2)\sqrt Y\), and (2) thereafter:
\[
 \begin{aligned}
 \sum_{Y<p\le2Y} \frac1{d_p}
 &=\int_1^\infty N_Y(t)\frac{dt}{t^2}\\
 &\le\frac{0.22(D-1)+2.4\log D+1.39Y/D}{\log Y}
 <\frac{1.13\sqrt Y}{\log Y}.
 \end{aligned}
\]
Indeed the first and last terms contribute at most \(1.106\sqrt Y\). The logarithmic term contributes less than \(0.0192\sqrt Y\), since \(\log(2.5\sqrt Y)/\sqrt Y\) decreases here and \(\log2500<8\). Division by \(Y\) and dyadic summation cost a factor at most \(2+\sqrt2\), giving (1) for integer \(Y\). For real \(Y\ge10^6\), start the same sum at \(\lfloor Y\rfloor\); the margin between \(1.13(2+\sqrt2)\) and \(3.9\) absorbs the ratio \(\sqrt{Y/\lfloor Y\rfloor}\log Y/\log\lfloor Y\rfloor<1.000002\). In particular \(T(10^6)<0.000283\).

## 2. Combine the tail with the exact finite phase bound

Use the six core periods \((6,20,21,156,364,1755)\) and period \(L=49140\). The mandatory overlap of the periods \(20,21\) gives the core upper width \(C_0=13348/L\), its sum of individual widths minus \(1/420\). If the chosen core covers \(C_0-\Delta\), let \(K_h\) be the sum of the widths of core rows coprime to outsider period \(h\), minus \(1/420\) if both \(20,21\) are in that subfamily. That subfamily covers at least \(K_h-\Delta\): after reinstating the omitted rows, their additional coverage is at most their total widths, less the mandatory overlap if it was not already counted. An outsider row is independent of the union of its coprime subfamily, so contributes at most \((1-K_h+\Delta)/h\) outside the actual core.

Sum the improved finite outsider bound for lifting primes through \(10^6\), and add the undiscounted tail \(T(10^6)\). The coefficient of \(\Delta\) is nonpositive because the sum of outsider widths is below 1 (it is already below \(0.047\), including the new tail bound). With ceiling rounding at scale \(10^{12}\), the finite discounted outsider sum is \(\le41936915231/10^{12}\) and its raw sum is \(\le46637835638/10^{12}\). Thus a fully rational upper bound is
\[
 \frac{15422686634451340}{49140000000000000}<0.313852.
\]
Nothing here uses a heuristic about the future distribution of Wieferich primes. The two named unlifted primes are already in the core, and the analytic tail upper-bounds all lifting primes beyond the finite cutoff by summing all odd primes there. The companion lower-bound problem of jointly aligning the retained phases is unchanged.

## Directed integer replay

The following verifies the finite outsider inventory and the last strict rational comparison. Number arithmetic in the small-modulus modular powers is exact since products are below \(10^{12}\); lifting and final arithmetic use BigInt. The analytic tail bound is not delegated to floating point.

```js
const P=1_000_000, sp=new Int32Array(P+1), Q=1000000000000n;
const core=[6,20,21,156,364,1755], L=49140n, C=13348n;
const fixed=new Set([2,3,5,7,13,1093,3511]);
const gcd=(a,b)=>b?gcd(b,a%b):a;
function pow(a,k,p){let t=1;for(;k;k=Math.floor(k/2),a=a*a%p)if(k%2)t=t*a%p;return t;}
function order(p){
 let h=p-1,b=h;
 while(b>1){const q=sp[b];while(h%q===0&&pow(2,h/q,p)===1)h/=q;while(b%q===0)b/=q;}
 return h;
}
function powBig(a,k,p){let t=1n;for(;k;k>>=1n,a=a*a%p)if(k&1n)t=t*a%p;return t;}
const ceil=(a,b)=>(a+b-1n)/b;
let U=0n,S=0n,n=0,W=[];
for(let p=2;p<=P;p++)if(!sp[p]){
 sp[p]=p;if(p*p<=P)for(let j=p*p;j<=P;j+=p)if(!sp[j])sp[j]=p;
 if(p===2)continue;
 const d=order(p),q=BigInt(p);
 const w=powBig(2n,BigInt(d),q*q)===1n;
 if(w)W.push(p);
 if(fixed.has(p)||w)continue;
 const h=p*d,M=BigInt(h), F=core.filter(x=>gcd(h,x)===1);
 let K=F.reduce((s,x)=>s+L/BigInt(x),0n);
 if(F.includes(20)&&F.includes(21))K-=L/420n;
 U+=ceil((L-K)*Q,L*M);S+=ceil(Q,M);n++;
}
const tail=283000000n, upper=C*Q+L*(U+tail), den=L*Q;
if(String(W)!=="1093,3511"||n!==78491||S+tail>=Q)throw Error("inventory");
if(upper*1000000n>=313852n*den)throw Error("upper bound");
console.log({n,U:String(U),S:String(S),upperNumerator:String(upper),den:String(den),upper:Number(upper)/Number(den),target3139:upper*10000n<3139n*den});
```
