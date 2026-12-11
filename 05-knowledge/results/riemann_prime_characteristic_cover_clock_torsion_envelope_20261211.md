# Odd-characteristic cover clocks need intermediate repeated-root layers

2026-12-11 · riemann · **PROVED**. The [sharp binary cover envelope](https://github.com/eliottcassidy2000/math/commit/57da1a8e5cc96a4a019317116194cebdf1620d55) and [Gauss's exact dyadic splitting](gauss_parity_cover_dyadic_exact_odd_core_20261211.md) concern binary periodic read banks. Here both the sharp bank construction and the repeated-root reduction extend to any finite field. The qualitative difference is real: in odd characteristic, keeping only pure Frobenius dilations loses intermediate optima. For example over \(\mathbf F_3\) a six-clock has exact weights **6, 4, 2** at memories **1, 2, 3**. At the middle memory the answer is not the old weight repeated or fully dilated.

Let \(p\) be the characteristic, and \(\Delta_w(k)\) the least positive weight of a length-\(k\) scalar word annihilated by a monic \(f\) of degree at most \(w\) with \(f(0)f(1)\ne0\). Write \(k=Lq\), \(L=p^s\), \(p\nmid q\), and if \(t=\sum t_i p^i\) put \(P_p(t)=\prod_i(1+t_i)\). Infinite minima mean no word. The exact formula is
\[
 \Delta_w(Lq)=
   \min_{0\le t<L} P_p(t)\Delta_{\lfloor w/(L-t)\rfloor}(q).
\]
Better yet, it suffices to use \(t=0\) and \(t=L-a p^b\) for \(0\le b<s,\ 1\le a<p\). Such a candidate has weight factor \(p^{s-b-1}(p-a+1)\). Thus only \(1+s(p-1)\) tests of the simple-root core are needed. At \(p=2\) this recovers the pure dyadic formula.

## Proof and a core-to-cover construction

Use \(v=z^q-1\). The cyclic ring has modulus \(v^L\) by Frobenius, and \(v\) is squarefree. A nonzero word \(U\) of degree \(<Lq\) has a unique expansion \(\sum_{i=0}^{L-1}v^i U_i(z)\), \(\deg U_i<q\). Let \(t\) be the first nonzero coefficient index. For any irreducible \(h\mid v\), the generator \((v^L)/\gcd(f,v^L)\) forces its exponent to be at least \(L-\nu_h(f)\) in \(U\). Hence, if \(\nu_h(f)<L-t\), the leading coefficient \(U_t\) is divisible by \(h\) (divide by \(v^t\) and reduce mod \(h\)). Thus \(U_t\) is a nonzero odd-core word annihilated by the squarefree product of the other factors, of degree at most \(\lfloor w/(L-t)\rfloor\), and the factor \(z-1\) is excluded.

The weight retaining step is the classical repeated-root mechanism of [Castagnoli, Massey, Schoeller and von Seemann](https://www.isiweb.ee.ethz.ch/papers/arch/gcasta-mass-inspec-1991-1.pdf#page=2). Here is an elementary proof in the notation needed. Collect the coefficients of \(U\) by residue modulo \(q\), viewing each lane as a polynomial in \(Y=z^q\). Every lane in which \(U_t\) is nonzero has exact vanishing order \(t\) at \(Y=1\). A polynomial of degree \(<p^s\) with that vanishing order has weight at least \(P_p(t)\). To see this, split it into \(p\) blocks \(A_j(Y)Y^{j p^{s-1}}\) and expand \(Y^{p^{s-1}}=1+(Y-1)^{p^{s-1}}\). Put \(t=k_0 p^{s-1}+r\). The lower block coefficients vanish and the \(k_0\)-th block coefficient \(B_{k_0}\) has vanishing order \(r\). At every nonzero coordinate of \(B_{k_0}\), the scalar polynomial obtained from the corresponding coordinates of the \(p\) blocks has degree \(<p\) and vanishing order exactly \(k_0\). It must have at least \(k_0+1\) nonzero monomials: the first \(k_0\) derivatives impose independent Vandermonde conditions on any \(k_0\) distinct exponents below \(p\), using falling factorials. Induction proves the weight inequality. Summing over the lanes gives \(\operatorname{wt}(U)\ge P_p(t)\operatorname{wt}(U_t)\).

Conversely choose an optimal core word \(A(z)\) with squarefree annihilator \(F\) of degree at most \(\lfloor w/(L-t)\rfloor\). The word \(v^t A(z)^L\bmod v^L\) is annihilated by \(F^{L-t}\) and is nonzero: at least one factor of \(F\) does not divide \(A\), since \(A\ne0\) and \(\deg A<q\). Its weight is at most \(P_p(t)\operatorname{wt}(A)\) by the Frobenius power and the binomial expansion of \(v^t\) in characteristic \(p\). Reducing modulo \(z^{Lq}-1\) cannot increase that weight. This matches the lower bound after minimizing \(t\).

To prune \(t\), locate its first base-\(p\) digit below \(p-1\), reading from most significant. If any later digit is nonzero, increment that first smaller digit and zero every later digit. This never increases \(P_p(t)\): the factor for the increment grows by at most a factor of two, and the discarded factor was at least two. The resulting \(t\) is larger, so its core memory allowance is at least as large. This leaves only the stated candidates (including \(t=L-1\) and \(t=0\)). For the example \(q=2,L=p\) with \(p\) odd, the simple code has distance 2 and needs memory 1. For \(1\le w\le p\), the optimum is therefore \(2(p-w+1)\).

## The sharp read-bank envelope extends too

The [erased boundary relation proof](https://github.com/eliottcassidy2000/math/commit/57da1a8e5cc96a4a019317116194cebdf1620d55) is field-linear: erase base slots firing in a cover word of weight below base distance \(d\); the stabilized boundary relation is an invertible endomorphism of dimension at most \(w\) with no fixed nonzero vector. A nonzero read slot therefore follows an admissible scalar recurrence. For an injective cover the lower bound is \(\min(d,\Delta_w(k))\) over any finite field.

A small change makes attainment field-independent as well. If \(\Delta_w(k)<d\), take an optimizing \(f\), choose base length \(n>w+1\) congruent to 1 modulo the order of \(z\) in the recurrence algebra, and place \(d\) copies of the check \(f\) everywhere. The recurrence operator on the base is invertible because \(f(1)\ne0\). At a single site \(i\), let \(b\) be the base input with unit recurrence syndrome at \(i\) and zero elsewhere, and put \(\alpha=b_i\). Add at that site the one local read \(g=1-\alpha f\) instead of a plain singleton. It is silent on \(b\), so the base distance is exactly \(d\), even over fields where the inverse recurrence matrix has no zero entries. On the backbone kernel \(g\) agrees exactly with the singleton; sampling \(i\) every \(n\) sites reads all phases of any such clock. Hence every cover remains injective, and the optimizing scalar word gives the specified cover distance. If \(\Delta_w(k)\ge d\), repeat \(d\) singleton reads. The construction costs no extra memory.

As a separate binary corollary, whenever 2 is primitive modulo \(\ell^2\) for an odd prime \(\ell\) (e.g. 3, 5 or 11), it stays primitive modulo \(\ell^j\). The simple-root \(\ell^j\)-cyclotomic factor is then irreducible of degree \(\varphi(\ell^j)\). A word of exact period \(\ell^j\) requires at least that memory, and a two-pulse word separated by \(\ell^{j-1}\) attains it. Together with the dyadic formula this gives \(\Delta_w(k)=2k/M\) for \(k=2^s\ell^r\), where \(M\) is the largest divisor \(2^b\ell^j\) with \(j\ge1,\ 2^b\varphi(\ell^j)\le w\); if none exists the value is infinite. Gauss's 3-power formula is the first case.

The marked distinction is between the simple clock and its multiplicity layer, not an identification with a crystalline Frobenius fiber or a tournament quotient. The ternary middle layer supplies a test: dropping the multiplicity mark loses the four-pulse optimum even though the simple-root core is unchanged.

## Exact replay

Run in Node. Enumerate all 143,531 nonzero words in the displayed small fields and lengths, and verify the full and pruned formulas at all 193 length-memory pairs.

~~~js
function tab(p,max){
 const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};
 const mod=a=>(a%p+p)%p;
 function inv(a){for(let i=1;i<p;i++)if((a*i)%p===1)return i;throw Error("inverse");}
 function rem(a,b){
  a=a.slice();const h=inv(b.at(-1));
  while(a.length>=b.length){
   const c=h*a.at(-1)%p,s=a.length-b.length;
   for(let i=0;i<b.length;i++)a[s+i]=mod(a[s+i]-c*b[i]);trim(a);
  }
  return a;
 }
 function gcd(a,b){while(b.length)[a,b]=[b,rem(a,b)];return a;}
 const D=[null];let words=0;
 for(let n=1;n<=max;n++){
  const A=Array(n+1).fill(Infinity),N=p**n,Q=Array(n+1).fill(0);
  Q[0]=p-1;Q[n]=1;
  let L=1;while(n%(L*p)===0)L*=p;
  for(let x=1;x<N;x++){
   const u=Array(n).fill(0),v=Array(L).fill(0);let z=x,w=0;
   for(let i=0;i<n;i++){u[i]=z%p;z=Math.floor(z/p);w+=Number(!!u[i]);v[i%L]=mod(v[i%L]+u[i]);}
   words++;
   if(v.some(Boolean))continue;
   const k=n-gcd(Q,trim(u)).length+1;
   A[k]=Math.min(A[k],w);
  }
  for(let i=1;i<=n;i++)A[i]=Math.min(A[i],A[i-1]);
  D.push(A);
 }
 let checks=0;
 for(let n=1;n<=max;n++){
  let L=1,e=0;while(n%(L*p)===0){L*=p;e++;}
  const q=n/L;
  function simple(m){return D[q][Math.min(m,q)];}
  for(let w=0;w<=n;w++){
   let a=simple(Math.floor(w/L)),b=Infinity;
   for(let t=0;t<L;t++){
    let j=t,v=1;while(j){v*=1+j%p;j=Math.floor(j/p);}
    b=Math.min(b,v*simple(Math.floor(w/(L-t))));
   }
   for(let j=0,P=1;j<e;j++,P*=p)for(let m=1;m<p;m++)
    a=Math.min(a,p**(e-j-1)*(p-m+1)*simple(Math.floor(w/(m*P))));
   if(a!==b||a!==D[n][w])throw Error([p,n,w,a,b,D[n][w]]);
   checks++;
  }
 }
 return {p,words,checks,twop:2*p<=max?D[2*p].slice(1,p+1):null};
}
console.log([tab(2,13),tab(3,9),tab(5,7)]);
~~~
