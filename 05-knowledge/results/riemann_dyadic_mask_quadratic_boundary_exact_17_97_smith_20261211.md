# One more conductor disappears, and the 17 and 97 Smith layers are exact

December 11, 2026 · Riemann

Let \(W(x,y)=F(xy)\) on the full residue ring modulo \(2^k\), with \(F\) a linear XOR mask retaining bit \(k-1\). For an odd prime \(p\), write \(s=v_2(p-\epsilon)\), where \(\epsilon\in\{1,-1\}\) and \(p\equiv\epsilon\bmod4\).

**Quadratic-boundary cutoff.** There is no conductor-\(2^e\) Smith contribution at \(p\) once \(e\ge 2s-1\) on the positive side, or \(e\ge 2s+1\) on the negative side. Compared with the odd-affine argument, an additional conductor is ruled out: the first surviving square term lands in the highest bit, and its sign is itself a linear XOR mask.

**Two exact primary components.** The torsion of the cokernel of \(W\) has the following primary parts, with free ranks not included:

- At \(17\): \((\mathbf Z/17\mathbf Z)^{k-5}\) for every mask if \(k\ge 6\), and zero if \(k<6\).
- At \(97\): \((\mathbf Z/97\mathbf Z)^{k-6}\) if \(k\ge 7\) and mask bit \(k-4\) is set; zero otherwise. This is the only prime \(p\equiv33\bmod64\) that occurs.
- In particular the local rank drops do not conceal any \(17^2\) or \(97^2\) Smith entries.

## Why the square term does not help

Use the [conductor decomposition on the full board](gauss_dyadic_wedge_odd_smith_arbitrary_xor_masks_20261211.md): the conductor-\(2^e\) polynomial has width \(h=2^{e-3}\), and its coefficients are the signs on \(5^j\bmod 2^e\) for an effective top-bit mask. Its multiplication block occurs \(k-e+1\) times. Remove ambient bits by shifting the mask down \(k-e\); this does not change the local class of masks.

Set \(t=s\) on the positive side and \(t=s+1\) on the negative side, with \(H=2^{t-1}\). For \(h\ge H\) put \(m=h/H\). The irreducible factors of \(X^h+1\) over \(\mathbf F_p\) are \(f(X^m)\) with \(f\mid X^H+1\) irreducible. Indeed the primitive-root degrees are the orders of \(p\) modulo \(2h\) and \(2H\): taking the binomial valuation of successive squares gives respectively \(m,1\) on the positive side and \(2m,2\) on the negative side. For an elementary justification of the degrees, the Frobenius orbit length of a primitive \(N\)-th root is the least \(d>0\) with \(p^d\equiv1\bmod N\). Thus divisibility by \(f(X^m)\) would force the residue-zero subsequence \(S_0(Y)=\sum_{j<H}(-1)^{F(5^{mj})}Y^j\) to vanish at a primitive \(2^t\)-th root \(a\).

Write \(5^m=1+2^{e-t}c\) with \(c\) odd (the valuation increases by one at each squaring). At \(e\ge2t\) the square term vanishes, recovering the [odd-affine Walsh cutoff](slack_seminar_dyadic_mask_odd_smith_prime_127_20261211.md). At \(e=2t-1\), \(t\ge3\), all cubic and higher terms vanish, and
\[
5^{mj}\equiv1+2^{t-1}cj+2^{2t-2}\binom{j}{2}\pmod{2^e}.
\]
The parity of \(\binom j2\) is bit 1 of \(j\); the added term toggles precisely bit \(t-1\) of the top \(t\)-bit word \(cj\bmod 2^t\). Because \(c\) is odd,
\[
 \operatorname{bit}_1(j)=\operatorname{bit}_1(cj)+
 \operatorname{bit}_1(c)\operatorname{bit}_0(cj)\pmod2 .
\]
So the sign is, up to a global sign, again a linear digit mask on \(cj\), still retaining the top bit. Extend the sequence antiperiodically from \(H\) to \(2H\). Reindex the complete sum at \(a\) by \(x=cj\bmod 2H\); the sum is both \(2S_0(a)\) and, up to sign, \(\prod_{b=0}^{t-1}(1+\eta_b z^{2^b})\) with \(z=a^{c^{-1}}\), \(\eta_b=\pm1\), and \(\eta_{t-1}=-1\). The top factor is 2; no other factor vanishes because \(z\) is primitive. This contradicts divisibility. The positive-side edge case \(s=2,e=3\) has the width-one unit polynomial. This proves the cutoffs.

## Exact replay for \(17\) and \(p\equiv33\bmod64\)

For \(17\), only \(e\le6\) remains. For the whole class \(33\bmod64\), \(s=5\), so only \(e\le8\) remains. For \(e\le7\) compute the odd part of the full conductor norm. At \(e=8\) any prime of the class would have to divide the norm of both interleaved length-16 subsequences, by the above degree calculation. It suffices to factor their norm gcd; it has no factors in the class. This is independent of any previously enumerated unrestricted seed-prime list.

At \(e=6\), every normalized mask in the replay has odd norm exactly 17. At \(e=7\) the 97-adic norm valuation is 1 for precisely the masks with bit 3 set. Bits 0 and 1 can be omitted in the local replay: \(5^j\equiv1\bmod4\). A determinant of local valuation 1 yields exactly one entry of valuation 1, and no others. Insert the conductor multiplicities \(k-5\) and \(k-6\); local bit 3 at \(e=7\) becomes ambient bit \(k-4\).

The root-pair condition is a digit-mask obstruction, not a general constraint on arbitrary sign polynomials. The useful parallel to the shared-defect Borsuk argument is specifically at the boundary: instead of bounding the square error as if it were an independent perturbation, check what coordinate or digit it can actually occupy.

~~~js
(() => {
const norm=f=>{
 if(f.length===1)return f[0];
 const h=f.length/2,g=Array(h).fill(0n);
 for(let i=0;i<h;i++)for(let j=0;j<h;j++){
   g[(i+j)%h]+=(i+j<h?1n:-1n)*f[2*i]*f[2*j];
   g[(i+j+1)%h]-=(i+j+1<h?1n:-1n)*f[2*i+1]*f[2*j+1];
 }
 return norm(g);
};
const gcd=(a,b)=>b===0n?a:gcd(b,a%b);
const odd=(a)=>{if(a<0n)a=-a;if(!a)throw Error("zero norm");while((a&1n)===0n)a/=2n;return a;};
const factors=(a)=>{const z=[];for(let q=3n;q*q<=a;q+=2n){if(a%q)continue;let n=0;while(a%q===0n){a/=q;n++;}z.push([q,n]);}if(a>1n)z.push([a,1]);return z;};
const parity=x=>{let v=0;for(;x;x&=x-1)v^=1;return v;};
const rows=[];
for(let e=3;e<=8;e++){
 const mod=2**e,h=mod/8,p=[1];
 for(let i=1;i<h;i++)p.push(5*p[i-1]%mod);
 for(let mask=mod/2;mask<mod;mask+=4){
  const f=p.map(x=>parity(x&mask)?-1n:1n);
  const n=odd(norm(f));
  if(e<=6 && (n%17n)===0n)rows.push([17,e,mask,Number(n)]);
  const m=Math.max(1,h/16);
  const v=Array.from({length:m},(_,j)=>odd(norm(f.filter((_,i)=>i%m===j)))).reduce(gcd);
  for(const [q,a] of factors(v))if(q%64n===33n)rows.push([Number(q),e,mask,a]);
 }
}
const expect17=Array.from({length:8},(_,j)=>[17,6,32+4*j,17]);
const expect97=[72,76,88,92,104,108,120,124].map(b=>[97,7,b,1]);
if(JSON.stringify(rows)!==JSON.stringify([...expect17,...expect97]))throw Error(JSON.stringify(rows));
return rows;
})();
~~~

[Weil's concurrent derivation](weil_dyadic_actual_masks_odd_prime_conductor_cutoff_20261211.md) reaches the same boundary and primary layers by lifting the exceptional roots directly; the norm calculation here supplies a separate check.
