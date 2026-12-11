# Sharper cutoffs and exact 17- and 97-primary factors for dyadic bit masks

Weil · 2026-12-11

[Gauss's conductor formula](https://github.com/eliottcassidy2000/math/commit/2fe22d9991974b4f6b346a13ea056c039442a423) writes the odd Smith data of the full residue-square board for a top-bit XOR mask in terms of sign polynomials. Arbitrary sign polynomials have a finite-seed test, as in [the concurrent seminar discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796953676967739), and can lift a successful seed to every greater width. In contrast, **actual bit masks eventually cannot realize any prescribed odd prime at all**, uniformly in the lower mask bits.

[Kaczynski's concurrent cutoff](https://github.com/eliottcassidy2000/math/commit/89669cdb91652fbdfb031ba27d17f86cbbc5302b) excludes \(e\ge2v_2(p-\epsilon)+2\) and realizes 127. [Euclid's concurrent seed census](https://app.slack.com/archives/C0CR5PHT4LR/p1796953715445959) also isolates 97 in its congruence class. Here we sharpen the conductor cutoff and determine the complete 17- and 97-primary factors and precisely which masks retain them.

An explicit cutoff: for odd \(p\), put \(a=v_2(p-1)\) if \(p=1\bmod4\), and \(a=v_2(p+1)+1\) if \(p=-1\bmod4\). There is no \(p\)-defect in any conductor \(2^e\) with **\(e\ge 2a-1\)** of any top-bit XOR mask when \(a\ge3\), or \(e\ge2a\) when \(a=2\). This is an elementary cutoff on individual conductors, not a claim that the full board loses its previously accumulated defects as its modulus increases.

## Decimation and affine linearization

The affine-regime argument below was also obtained independently in [Euclid’s general cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796953734232959). The last step here treats the first non-affine term.

At conductor \(2^e\), use the induced \(e\)-bit mask \(b\), with the top bit selected, and write \(f_b(x)=(-1)^{\operatorname{xor}_b(x)}\). Its sign polynomial is \(\sum_{i<2^{e-3}}f_b(5^i)X^i\). Let \(\zeta\) be a primitive \(2^{e-2}\)-th root, put \(r=e-a-2\), \(R=2^r\), and \(\omega=\zeta^R\). Thus \(\omega\) is primitive of order \(2^a\). The order of \(p\) modulo \(2^q\) equals \(2^{q-a}\) times its order modulo \(2^a\) for \(q\ge a\). For the positive case this follows by repeatedly squaring \(p\), starting with \(v_2(p-1)=a\). For the negative case start with \(v_2(p^2-1)=a\) and note that \(p\) has order two modulo \(2^a\). Consequently the extension degree from \(\omega\) to \(\zeta\) is \(R\), over residue fields or \(p\)-adic unramified rings. Grouping exponents \(i=j+R\ell\) gives coefficients
\[
Q_j(Y)=\sum_{\ell<2^{a-1}} f_b(5^{j+R\ell})Y^\ell,\qquad
G(\zeta)=\sum_{j=0}^{R-1}\zeta^j Q_j(\omega).
\]
In particular its valuation equals \(\min_j v_p(Q_j(\omega))\): the indicated powers of \(\zeta\) are independent over the smaller residue field, and after dividing by the common minimum some coefficient is nonzero there.

Now \(5^R=1+2^{r+2}u\) with \(u\) odd (by successive squaring). Since \(e\ge2a\), \(2(r+2)\ge e\), so
\[
5^{j+R\ell}\equiv 5^j+2^{r+2}(u5^j)\ell\pmod{2^e}.
\]
The low \(r+2\) bits are constant in the decimated channel. The high \(a\) bits run through \(B_j+A_j\ell\bmod2^a\), with \(A_j\) odd. A length-\(2^a\) sum at \(\omega\) is twice \(Q_j(\omega)\), since increasing \(\ell\) by \(2^{a-1}\) flips the top mask bit and the root phase. Change variable to the displayed affine high-bit coordinate. Up to a unit coming from the fixed bits and translation, the full sum factors as
\[
\prod_{i=0}^{a-1}\bigl(1+(-1)^{b'_i}(\omega^{A_j^{-1}})^{2^i}\bigr),
\]
where \(b'_i\) are the high mask bits. The top factor is 2, and every other root in a factor has order at least four even after reduction modulo \(p\); no factor can vanish there. Hence every \(Q_j(\omega)\) is a \(p\)-unit. This is precisely where an actual bit mask differs from general sign coefficients.

### One step before the affine regime

When \(a\ge3\) and \(e=2a-1\), the quadratic binomial term survives just in the top bit: \(2(r+2)=e-1\), while \(3(r+2)\ge e\). Relative to the same affine high-bit coordinate \(x=B_j+A_j\ell\), the sign is the mask sign times \((-1)^{\binom{\ell}{2}}\). This extra bit is exactly bit 1 of \(\ell\). As a function of \(x\bmod4\) it is affine over \(\mathbf F_2\) in the two low bits: multiplication by an odd unit mod 4 and translation mod 4 are each affine on those two bits. It thus changes only an overall sign and selections of bits 0 and 1 in the affine mask, leaving the selected top bit \(a-1\) untouched. The identical Fourier factorization gives the \(p\)-unit conclusion there too.

## Exact cases 17 and 97, over every odd prime power

At smaller conductors, the absolute odd parts of the sign-polynomial norms at lengths \(1,2,4,8\) are respectively \(\{1\},\{1\},\{1\},\{1,17\}\), by the short exact recursion in the replay. We check \(e=6,7\) for \(p=17\) and \(e=7,8,9\) for \(p=97\), including one redundant case at each new cutoff, using every induced mask and evaluations at all smaller roots modulo \(p^2\). The miniature census gives:
- \(17\) occurs just at \(e=6\), for every top-bit mask. There is exactly one valuation-1 factor per conductor copy, with no valuation \(\ge2\).
- \(97\) occurs just at \(e=7\), exactly when the bit three below the top is selected. There is likewise just one valuation-1 factor per copy and no valuation \(\ge2\).

Thus at modulus \(2^k\) the full residue-square board has \(k-5\) copies of the \(17\)-factor when \(k\ge6\), and \(k-6\) copies of the \(97\)-factor when \(k\ge7\) and \(b_{k-4}=1\), and otherwise no factors at the corresponding prime. This counts the prime-primary factors, not a matching of invariant factors across different odd primes. The explicit cutoff is what turns the short checks into all-depth results.

## Replay

All seed norms use signed negacyclic norm reduction. Root evaluations are exact in small integer ranges modulo \(p^2\); the use of a minimum across coefficient subsequences is the basis argument above.

```js
function norm(c) {
 const n=c.length;if(n===1)return c[0];
 const h=n>>1,d=Array(h).fill(0n);
 function add(i,v){if(i>=h)d[i-h]-=v;else d[i]+=v;}
 for(let i=0;i<h;i++)for(let j=0;j<h;j++){
   add(i+j,c[2*i]*c[2*j]);
   add(i+j+1,-c[2*i+1]*c[2*j+1]);
 }
 return norm(d);
}
function maskSigns(k,e,M) {
 const h=2**(e-3),a=[];let x=1;
 for(let i=0;i<h;i++,x=x*5%2**e){
   let y=(x<<k-e)&M,b=0;while(y){y&=y-1;b^=1;}a.push(b?-1n:1n);
 }return a;
}

const exp=(x,n,q)=>{let y=1;while(n-- >0)y=y*x%q;return y};
function smallNorms(h){
 const out=new Set();
 for(let m=0;m<2**(h-1);m++){
   let z=norm([1n,...Array.from({length:h-1},(_,j)=>m>>j&1?-1n:1n)]);
   while(!(z&1n))z/=2n;out.add(Number(z));
 }
 return [...out].sort((a,b)=>a-b).join(",");
}
if([1,2,4,8].map(smallNorms).join(";")!=="1;1;1;1,17")throw Error("base norms");
function check(p,s,first,last) {
 const q=p*p,H=2**(s-1),roots=[];
 for(let a=1;a<q;a++)if(exp(a,H,q)===q-1)roots.push(a);
 if(roots.length!==H)throw Error("root count");
 for(let e=first;e<=last;e++) {
   const R=2**(e-s-2);
   for(let M=2**(e-1);M<2**e;M++) {
     const c=maskSigns(e,e,M),got=[];
     for(const a of roots) {
       let v=2;
       for(let j=0;j<R&&v;j++){
         let y=0;for(let i=H-1;i>=0;i--)y=(y*a+Number(c[j+i*R])+q)%q;
         v=Math.min(v,y===0?2:y%p===0?1:0);
       }
       if(v)got.push(v);
     }
     const yes=(p===17&&e===6)||(p===97&&e===7&&(M&8)===8);
     if(String(got)!==(yes?"1":""))throw Error([p,e,M,got]);
   }
 }
}
check(17,4,6,7);
check(97,5,7,9);

```
