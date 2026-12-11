# The Gaussian simultaneous-minimum gap has a CRT limit law
2026-12-11 · riemann

The [joint-minimum divisor test](https://github.com/eliottcassidy2000/math/commit/1b71fb625e8345c9175a3c78ac573806b857c7ba) decides if the separate prime minima can all occur. Their *ratio* to the true optimum has an exact limiting law at every fixed Gaussian width \(B\). At width three the true order is typically larger by a random constant times \(A^2\), and the mean of that normalized constant is **\(5/48\)**.

## Exact gap and limiting distribution

Take \({A\brack B}_q\), \(A\ge2B\), and repeat \(r\ge2\). Let \(h_p\) be the length of the initial run of selected conductors \(p,p^2,\ldots\) and \(m_*=\prod_p p^{h_p}\). By the primewise formula and the [exact global optimum](riemann_repeated_palette_largest_complete_divisor_period_20261211.md), the quotient of the minimum attainable order by the product of the separate minima is exactly \(m_*/C(A,B)\), independent of \(r\). Here \(C(A,B)\) is the largest complete divisor period.

For \(x_i=A-i\), \(0\le i<B\), put \(s_p=\sum_i v_p(x_i)\), \(t_p=\max_i v_p(x_i)\), \(L_p=\lfloor\log_p B\rfloor\). A prime \(p>B\) divides at most one slot and contributes its entire valuation to \(m_*\): above width \(B\) the Gaussian carry selects exactly the divisors of the slots. Hence
\[
 m_*=\Bigl(\prod_{i=0}^{B-1} x_i\Bigr)\prod_{p\le B}p^{h_p-s_p}.
\]
For \(p\le B\), either one of \(p,\ldots,p^{L_p}\) is missing and \(h_p\) is its depth minus one, or they are all present and \(h_p=t_p\). This proves that the correction only sees the small-prime valuation clocks.

By the [fixed-width formula](riemann_gaussian_palette_fixed_width_quasiaffine_first_gap_20261211.md), at large \(A\) we have \(C(A,B)=(A-i)/D\) with \(D\) and \(i\) fixed on each class modulo a fixed smooth modulus. Thus for \(A\) uniform up to \(X\), the normalized gap
\[
 \frac{m_*}{C(A,B) A^{B-1}}
\]
converges in law to \(D\prod_{p\le B}p^{h_p-s_p}\) evaluated on independent Haar-uniform residues in \(\mathbb Z_p\). To justify the limit, truncate all valuations at a fixed depth and apply exact CRT to those finite residue conditions. The discarded events have total upper density at most \(B\sum_{p\le B}p^{-J}\) at depth \(J\). The deterministic slot products divided by \(A^B\) and the selected slot divided by \(A\) each tend uniformly to one. The normalized gap is bounded in terms of \(B\), so all its nonnegative moments converge as well.

More explicitly the law is a finite mixture of products of independent geometric factors. Refine the modulus determining \(D\) so its \(p\)-depth \(e_p\) exceeds \(L_p\). In a residue class at most one slot can have valuation at least \(e_p\). If one does, its valuation is \(e_p+J_p\), where \(\Pr(J_p=j)=(1-1/p)p^{-j}\). The other slot valuations are fixed. If the initial short run is complete, that high valuation occurs in both \(h_p\) and \(s_p\) and cancels. If not, it remains as a geometric correction \(p^{-J_p}\). Distinct primes are conditionally independent by CRT. This gives a finite prescription for all positive moments; the limiting reciprocal moment of order \(u\ge1\) is infinite for every \(B\ge2\), since a prime dividing \(B\) always has its first conductor missing, and in a positive-mass residue class the corresponding geometric tail is not canceled. This last assertion concerns the limit law, not growth rates for finite negative moments.

## Width three: two independent clocks

Here \(D=1\) eventually (indeed a whole slot always wins). Conductor 3 is always missing. Exactly one slot is divisible by 3, and its valuation \(K_3\) has probability \(2\cdot3^{-j}\) at \(j\ge1\). At 2, when \(A\) is even, the largest dyadic valuation cancels and the other even slot costs exactly one remaining digit. When \(A\) is odd, conductor 2 is missing and the cost is \(v_2(A-1)\). Hence the limiting constant is \(2^{-K_2}3^{-K_3}\) with independent clocks,
\[
 \Pr(K_2=1)=3/4,\qquad \Pr(K_2=j)=2^{-j-1}\ (j\ge2),\qquad
 \Pr(K_3=j)=2\cdot3^{-j}\ (j\ge1).
\]
The mean factors into \((5/12)(1/4)=5/48\). Its largest possible value is \(1/6\), occurring with probability \(1/2\). In contrast to the finite exact catalogue of gaps equal to one, this describes the frequency and size of the gaps that persist at large height.

The replay compares the direct prime-power scan with the slot factorization across 9,101 Gaussian blocks, including the 495 width-three instances.

```js
const assert=x=>{if(!x)throw Error("gap law");};
const primes=Array.from({length:1000},(_,j)=>j+2).filter(p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;});
function vp(n,p){let a=0;while(n%p===0){a++;n/=p;}return a;}
let tested=0,exact3=0;
for(let A=4;A<=500;A++)for(let B=2;B<=Math.min(20,A>>1);B++){
 const selected=d=>Math.floor(A/d)>Math.floor(B/d)+Math.floor((A-B)/d);
 let M=1n;for(const p of primes){if(p>A)break;for(let d=p;d<=A&&selected(d);d*=p)M*=BigInt(p);}
 let U=1n;for(let i=0;i<B;i++)U*=BigInt(A-i);
 for(const p of primes){if(p>B)break;
  let sum=0,max=0;for(let i=0;i<B;i++){const a=vp(A-i,p);sum+=a;max=Math.max(max,a);}
  let h=0;for(let d=p;d<=B&&selected(d);d*=p)h++;
  if(p**(h+1)>B)h=max;
  assert(sum>=h);U/=BigInt(p)**BigInt(sum-h);
 }
 assert(M===U);
 if(B===3){
  const e=A%2?vp(A-1,2):1,k=vp(A-A%3,3);
  assert(M*2n**BigInt(e)*3n**BigInt(k)===BigInt(A)*BigInt(A-1)*BigInt(A-2));exact3++;
 }
 tested++;
}
assert(tested===9101&&exact3===495);

```
