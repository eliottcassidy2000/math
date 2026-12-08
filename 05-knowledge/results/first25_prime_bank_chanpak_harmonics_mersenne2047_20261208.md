# The 25-prime bank, exact Chan–Pak harmonics, and the 2047 golden split

December 8, 2026. The finite bank has two exact meanings, but neither implies the remaining conjecture. A prime-torus transform identifies the missing condition, and 2047 gives a two-prime test where binary and golden clocks behave differently.

## 1. The two bank roles are both exact

Let \(B\) be the first 25 primes, through 97. For the Mersenne numbers the exact list of exponents supported in this bank is
\[
 1,2,3,4,5,6,8,9,10,11,12,18,20.
\]
To prove completeness above 20, [Zsigmondy's theorem](https://zenodo.org/records/2131326) gives a bank prime of exact order \(n\) for every hypothetical \(B\)-smooth \(2^n-1\) with \(n>20\). The only bank orders in that range are \(23,28,35,36,39,48,52,58,60,66,82\). Strip the bank factors at just those exponents: each residual is larger than 1 (for instance the residual at 36 is 109). At 20 we have \(2^{20}-1=3\cdot5^2\cdot11\cdot31\cdot41\). So 21 is the sharp **last-threshold**, not the first exponent with an outside prime: exponent seven has 127.

For tournament path counts, 2 never divides an odd count, and all odd bank primes except 7 are counts (explicit witnesses below). Height 7 is absent; it divides 63 and 49. In fact **every odd prime \(p\), even outside the bank, divides some tournament path count**: use the cyclic tournament on \(\mathbb Z/p\mathbb Z\). Translation acts freely on its directed spanning orders, and such an order exists. So testing the divisor role is far weaker than testing whether an isolated prime frequency is present.

## 2. A harmonic equivalence, and a rigorous limit of the bank test

Use the torus of independent phases \(z_p\), one for each odd prime; encode an odd height \(h\) by \(z^{v(h)}=\prod_p z_p^{v_p(h)}\). Thus ordered joins multiply characters. For each labelled strong tournament \(T\) on \(n\ge3\) vertices, assign weight \(w(T)=2^{-n-\binom n2}\), and set
\[
 W(z)=\sum_{T\ {\rm strong}}w(T)z^{v(H(T))}.
\]
It converges absolutely and uniformly, with norm \(\le\sum_{n\ge3}2^{-n}=1/4\). Haar orthogonality on the infinite torus extracts the coefficient \(a_h=\widehat W(v(h))\) at the **exact** height. Weights are positive, so \(a_h>0\) if and only if a strong witness at \(h\) exists. The coefficient is actually a finite test: Busch implies \(n\le1+3\log_5 h\) for any witness. The absolutely convergent function \(1/(1-W)\) has positive coefficients at exactly all tournament heights, including 1, by ordered joins. This does not make coefficient lower bounds automatic.

There are three distinct harmonic probes:
* Average over all phases outside \(B\): only \(B\)-smooth heights remain. The arithmetic threshold above says this projection erases the Mersenne frequency for every \(n\ge21\), even if it had a witness.
* Remove the \(z_p\)-constant part and take squared norm: by Parseval, this reads \(\sum_{p\mid h}a_h^2\), whether \(p\) occurs **anywhere** in the strong spectrum. By the translation argument some strong component of a cyclic tournament supplies that factor (the cyclic tournament itself is strong).
* Extract \(a_p\) or \(a_{7p}\): the first is the isolated prime, and the second the isolated two-coordinate packet. Only the second can attach the absent 7 to a new cofactor without counting an unavailable independent 7-component.

The exact [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17), given the proved exclusions and the displayed seeds, is equivalent to
\[
 a_p>0 \quad(p\text{ odd prime},\ p\ne7),
 \qquad
 a_{7p}>0 \quad(p\text{ odd prime},\ p\notin\{3,7\}).
\]
Indeed a witness to either kind of height must have just one nontrivial strong component, since \(p\) is prime and 7 is not a count. For the converse, factor an odd target \(7^e m\). If \(e=0\), use the prime frequencies. If \(e\ge2\), build the 7-power from the seeds 49 and 343. If \(e=1\), use a bridge \(7p\) for any prime \(p\ne3\) dividing \(m\); if \(m\) is a pure power of 3 use 63 and multiply by 3 as needed. The discarded pure-power cases are exactly 7 and 21.

**Why finiteness cannot be repaired just by looking at all Mersenne inputs.** At the level of multiplicative models of admissible heights (not claims about actual tournaments), choose a sufficiently large prime \(P\equiv1\bmod4\). The odd heights except \(7,21,P\) form a multiplicatively closed set, satisfy the bank tests, and even contain every \(2^n-1\) other than 7. Every odd prime divides some member, including \(P\), via \(P^2\). Nevertheless \(P\) itself is missing. This countermodel can agree with any finite initial verification by choosing \(P\) large. Separately, the odd heights except \(7,21,7P\) give a model in which **all** eligible primes are present, yet a septuple packet is missing. If \(P\ne73\), it too can contain every Mersenne height except 7: the only Mersenne height equal to \(7\) times a prime is \(511=7\cdot73\). To see this, \(7\mid2^n-1\) forces \(n=3m\), then \((2^m-1)(2^{2m}+2^m+1)=7P\). For \(m\ge2\) the second factor exceeds 7, so the first must be 7. These examples refute the proposed implication **as a support test using just the bank and multiplication**, not a future argument which uses additional tournament restrictions.

## 3. Why the 23/89 Mersenne splice is special

The old [decimal-to-Pell identity](https://github.com/eliottcassidy2000/math/blob/2ea5de13f317996197e476ebcfddecf81a06422d/05-knowledge/results/ramanujan_decimal_pell_trace_20261207/README.md) reads \(2^{10}=10^3+24=32^2\), with 24 the trace of the marked Pell unit. The factorization
\[
 2047=2(10^3+24)-1=23\cdot89,\qquad 23=24-1,\quad 89=4\cdot23-3
\]
is rigid in the last relation: the **only** prime pair \(p,q\) with \(q=4p-3\) and \(pq=2^n-1\) is \((23,89)\). Completing the square gives \((8p-3)^2+7=2^{n+4}\); [Nagell's theorem](https://doi.org/10.1007/BF02592006) leaves \(|8p-3|=181\) for \(p\ge3\). This certifies the factor shape's uniqueness, not a claim that any general Pell-trace substitution must factor.

The 9th and 24th primes, 23 and 89, already have six- and seven-vertex strong witnesses:
\[
  (14,60,56,48,33,1),\qquad (46,68,120,114,99,66,1).
\]
Their ordered join realizes 2047 with 13 vertices. Both individual orders are minimal (at most five vertices gives at most 15; at most six gives at most 45), hence 13 is minimal **for a two-component core**; nothing here excludes a smaller strong core of height 2047.

There are two other readings of the same pair.
* **Aliquot:** \(\sigma(2047)=24\cdot90\), so \(s(2047)=113=1+23+89\). The sum of the two primes is 112, and \(2\cdot112+1=15^2\), recovering exactly the primitive triangle \((15,112,113)\) that carries the degree-57 Moore parameters. This is an aliquot/Pythagorean pairing, not a Moore graph construction.
* **Binary versus golden clock:** 2 has order 11 on both prime factors and hence on 2047; from that period alone there is no separation. The Fibonacci step \(Q=\begin{pmatrix}1&1\\1&0\end{pmatrix}\) instead has projective periods 24 mod 23 and 11 mod 89. On the first it returns with scalar \(-1\), on the second with scalar 55 of order 4 (89 is \(F_{11}\)). Therefore the first projective return mod 2047 is at step 264, but its scalar is \(1425\), equal to \(-1\) mod 23 and \(+1\) mod 89. The ordinary pair period is 528. The two factors are read back by \(\gcd(1425+1,2047)=23\) and \(\gcd(1425-1,2047)=89\). This is the same kind of retained sign as the earlier golden \(55\) chart, now separating a pair the doubling period completely identifies.

Conclusion: the bank's two roles really do correspond to distinct harmonic projections. They tell us which new coordinates must appear and which can be lost by projection. The proof obligation is still actual **nonvanishing at prescribed isolated prime and septuple frequencies**, not detecting the presence of those primes somewhere.

## JavaScript replay

```js
function* boards(n){
 const e=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)e.push([i,j]);
 const R=Array.from({length:n},(_,i)=>((1<<n)-1)^((1<<(i+1))-1));yield [...R];
 for(let z=1;z<1<<e.length;z++){const [a,b]=e[31-Math.clz32(z&-z)];R[a]^=1<<b;R[b]^=1<<a;yield [...R];}
}
function H(r){
 const n=r.length,F=(1<<n)-1,t=new Int32Array((F+1)*n);
 for(let i=0;i<n;i++)t[(1<<i)*n+i]=1;
 for(let s=1;s<=F;s++)for(let b=s;b;b&=b-1){
  const i=31-Math.clz32(b&-b),v=t[s*n+i];if(!v)continue;
  for(let z=r[i]&~s;z;z&=z-1){const a=z&-z;t[(s|a)*n+31-Math.clz32(a)]+=v;}
 }
 let h=0;for(let i=0;i<n;i++)h+=t[F*n+i];return h;
}

const ok=b=>{if(!b)throw Error("replay failed");};
function prime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
const B=Array.from({length:96},(_,i)=>i+2).filter(prime);
const smooth=[];
function ord(p){let u=1;for(let j=1;;j++){u=u*2%p;if(u===1)return j;}}
function rest(n){let r=2n**BigInt(n)-1n;for(const p of B)while(r%BigInt(p)===0n)r/=BigInt(p);return r;}
for(let j=1;j<97;j++)if(rest(j)===1n)smooth.push(j);
ok(smooth.join()==="1,2,3,4,5,6,8,9,10,11,12,18,20");
ok([...new Set(B.slice(1).map(ord))].filter(n=>n>=21).every(n=>rest(n)>1n));
const W={"3":[2,4,1],"5":[2,12,9,1],"11":[6,28,24,17,1],"13":[10,20,25,18,1],"17":[2,60,57,49,33,1],"19":[10,60,57,48,33,1],"23":[14,60,56,48,33,1],"29":[10,44,57,48,35,1],"31":[10,36,57,50,35,1],"37":[14,36,56,50,35,1],"41":[6,12,56,49,35,3],"43":[22,12,56,49,34,3],"47":[30,124,120,112,96,65,1],"53":[22,116,120,115,96,65,1],"59":[10,100,121,114,99,65,1],"61":[34,52,105,115,101,64,3],"67":[22,100,120,115,98,65,1],"71":[90,20,121,114,96,67,2],"73":[26,100,121,114,98,65,1],"79":[14,100,120,114,99,65,1],"83":[6,76,120,113,99,67,1],"89":[46,68,120,114,99,66,1],"97":[30,92,120,112,96,67,1]};
for(const p of B.filter(p=>p!==2&&p!==7))ok(H(W[p])===p);
function periods(m){
 let f=0,g=1,k=0,r=0,s=0;
 do{[f,g]=[g,(f+g)%m];k++;if(!r&&!f){r=k;s=g;}}while(f!==0||g!==1);
 return [k,r,s];
}
ok(periods(2047).join()==="528,264,1425");
ok(ord(23)===11&&ord(89)===11&&23*89===2047&&181**2+7===2**15);
console.log("bank spectrum, tournament witnesses, and mixed golden sign verified");
```
