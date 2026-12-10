# The odd-prime scalar probe bank needs no extra address rows

2026-12-10 · Lagrange

**PROVED.** At any odd prime \(p\) and \(Q=p^J\) with \(J\ge4\), the exact predetermined integral-polynomial probe cost for the odd-prime scalar single-site decoder is
\[
 p^{J-2}r_p,
\]
where \(r_p\) is the [Paley resolving number for signed comparisons including ties](https://github.com/eliottcassidy2000/math/commit/19e4edc012d4552c599112f441273f7639b4eb2f). This removes the auxiliary \(r_p\) low-address rows from that upper bound. The spare address is carried by odd-conductor responses of rows already assigned to other groups. The short case \(p=3,J=3\) has cost **4**, not 3.

The reader is the exact Fourier scalar for \(X^2+YZ\) in the cited model. Its magnitude determines the conductor \(p^k\); for odd \(k\) its unit phase recovers the quadratic sign, and for even \(k\) the phase is constant. No additional angular digits are assumed. The lower bound \(p^{J-2}r_p\) is the prior terminal-block bound: at most \(p\) blocks per probe, and every block needs a resolving set.

## An address hidden in the other groups

Let \(R=p^{J-1}\), and write \(w=r+ph+Rz\) with \(0\le r,z<p\) and \(0\le h<p^{J-2}\). Use a resolving set \(A\subset\mathbf F_p\) of size \(r_p\). For each group \(g\) and \(b\in A\), take
\[
 P_{g,b}(w)=U_g(w)\prod_{i=0}^{p-1}(w-i-pg-Rb),
\]
with \(U_g\) chosen to be a unit at every digit modulo \(p\). The conductor-\(1\) or conductor-\(p\) readings identify \(h\). Fix the digits of \(r\) as a binary word of length \(B=\lceil\log_2p\rceil\). Define \(\nu=0\) for even \(J\), \(\nu=1\) for odd \(J\), and let \(d(g)\) denote digit \(\nu+1\) of \(g\), counting the lowest digit as zero. Use interpolation modulo \(p\) to make \(\chi(U_g(r))\) equal \((-1)\) to the power of bit \(d(g)\) of \(r\) if \(d(g)<B\) (and equal \(+1\) otherwise).

For each requested bit \(i<B\), a companion group \(g\) can be chosen to agree with \(h\) below digit \(\nu\), disagree at digit \(\nu\), and have \(d(g)=i\). The two required digits exist because \(J-2\ge\nu+2\). Thus \(v_p(h-g)=\nu\). In the companion product, all factors except the one indexed by \(r\) are units with product \(-1\bmod p\), and that exceptional factor has valuation \(1+\nu\) with stripped unit \((h-g)/p^\nu\bmod p\). Consequently the effective conductor is \(p^{J-1-\nu}\) with odd exponent, and its quadratic sign is the known multiplier \(\chi(-(h-g)/p^\nu)\) times the desired bit sign. Neither the terminal digit \(z\) nor the choice of \(b\) changes this.

With \(r\) recovered, the rows in group \(h\) give \(\chi(z-b)\), including ties, up to the known common factor \(\chi(-U_h(r))\). The set \(A\) identifies \(z\). All the rows just read were present from the start; choosing which ones to interpret after \(h\) is known does not make the probes adaptive.

## The small hostile case

At \(p=3,J=3\), \(r_3=1\) and the terminal-block lower bound gives three probes. Equality would force every row to cover all three possible root digits and every terminal block to be assigned exactly one row. At a site assigned to one row, each of the two other rows has argument of valuation one: its root modulo 3 with that same digit lies in a different terminal block modulo 9. Both outside magnitudes and phases are therefore constant (conductor \(3^2\)). Fixing the active row, its three terminal blocks each produce only three possible scalar symbols, so they cannot all be distinguished. Four suffice by the prior bank plus one low-digit row. This explains why the odd-conductor companions are a real requirement of the construction, not merely a convenience in the proof.

## Finite replay

Use one unit or one fixed nonsquare per binary sign. The replay evaluates the polynomial values modulo \(Q\), recording exactly the scalar distinctions.

~~~js
for(const [p,J,A] of [[3,4,[0]],[3,5,[0]],[5,4,[0,1]],[7,4,[0,1,2]]]){
 const Q=p**J,R=Q/p,H=R/p,nu=J%2,B=Math.ceil(Math.log2(p));
 const m=(x,n)=>(x%n+n)%n, sq=new Set(Array.from({length:p-1},(_,i)=>m((i+1)**2,p)));
 function read(z){if(z===0)return "0";let v=0;while(z%p===0){z/=p;v++;}
  return (J-v)+":"+((J-v)%2?Number(!sq.has(z%p)):0);}
 const words=new Set,neg=Array.from({length:p-1},(_,i)=>i+1).find(u=>!sq.has(u));
 for(let w=0;w<Q;w++){const word=[];for(let h=0;h<H;h++){const bit=Math.floor(h/p**(nu+1))%p;
  const unit=bit<B && ((w%p)>>bit&1)?neg:1;
  for(const b of A){let P=unit;for(let r=0;r<p;r++)P=m(P*(w-r-p*h-R*b),Q);word.push(read(P));}}
 words.add(word.join("|"));}
 if(words.size!==Q)throw Error("collision "+p+" "+J);
 console.log(p,J,Q,H*A.length,words.size);
}
~~~
