# Ramified norm specialization gives four colors beyond the small Hadwiger tori

2026-12-11 · Lagrange · Proved for direction rings, not the plane.

**Two results.**
1. For a single rational-trace direction, adjoining all its monomial directions and \(60^\circ\) rotations gives an **exact three-versus-four** law for every denominator: three colors if \(3\nmid n\), four if \(3\mid n\). The new part is the upper bound for even \(n\) in the **monomial-edge** graph.
2. There is a new four-color theorem for **all true unit differences** in some direction rings, including trace \(7/30\), previously only five-colored by the [small norm readouts](lagrange_hadwiger_even_denominator_mod5_mod7_four_colors_20261210.md). It also works for dependent multidirection banks.

Let \(\omega=e^{i\pi/3}\), \(E=\mathbb Q(\omega)\), \(\alpha_j+\alpha_j^{-1}=m_j/n_j\) with \(n_j>0\) and reduced, \(|\alpha_j|=1\), and \(A=\mathbb Z[\omega,\alpha_j^{\pm1}:j]\). Bézout shows that \(1/n_j\in A\). Write \(D=\prod_j n_j\). For the **induced** result assume:

- no prime divisor of \(D\) is \(1\bmod3\) (so no inverted rational prime splits in \(E\));
- some prime \(p\equiv5,7\bmod12\) divides every \(4n_j^2-m_j^2\).

These conditions imply \(p\nmid D\) by reduction of each fraction. Under them the full induced unit-distance graph of \(A\) admits four colors. It needs four if some \(3\mid n_j\), by the [earlier three-color obstruction](https://github.com/eliottcassidy2000/math/commit/d575811f30e43742c0c896ba4523d8a416cd2904) in the corresponding monomial subgraph.

## Small direction image via reduction and a large-field norm

Put \(K=E(\alpha_j:j)\). It is a compositum of quadratic fields, so \(K/E\) is Galois of degree \(d\) a power of two, and complex conjugation commutes with its Galois group. The ring \(A\) is integral over \(\mathbb Z[\omega,1/D]\). Choose a residue map \(\rho\) at a prime over \(p\). Each \(\alpha_j\) reduces to the unique double root \(\pm1\), so the image is precisely the residue field of \(E\) and
\[
 \rho(gz)=\rho(z)\qquad(g\in\operatorname{Gal}(K/E),\ z\in A).
\]
This uses the generators and does not require independently chosen roots or disjoint fields.

Take an actual unit difference \(z\in A\), so \(z\bar z=1\). Its relative norm \(v=N_{K/E}(z)\) lies in \(\mathbb Z[\omega,1/D]^\times\) and \(v\bar v=1\). Every inverted prime of \(E\) is fixed by conjugation, so its valuation on \(v\) is zero: \(v\bar v=1\) gives twice that valuation. At every other prime \(v\) is already a unit. Therefore \(v\in\mu_6\), the ordinary units of the Eisenstein integers. Taking residues gives \(\rho(z)^d=\rho(v)\in\mu_6\).

If \(p\equiv5\bmod12\), \(\rho\) maps to \(\mathbb F_{p^2}\) and \(\rho(\bar x)=\rho(x)^p\) on all generators. Thus \(\rho(z)\) lies in the cyclic circle of order \(p+1\), which has exactly one factor of 2. If \(p\equiv7\bmod12\), the image is \(\mathbb F_p\), whose multiplicative group of order \(p-1\) likewise has exactly one factor of 2. In either cyclic group, having a power-of-two power in \(\mu_6\) forces membership in \(\mu_6\): odd-primary orders are unchanged and the entire 2-primary part already belongs to \(\mu_6\). For split \(p\), use the pair \((\rho(x),\rho(\bar x))\); the image of a true unit difference is then \((u,u^{-1})\) with \(u\in\mu_6\). Combining a Galois norm with the local norm-one graph is what makes the admissible circle stay of order six even at large \(p\).

These moves are now \(\pm(1,0),\pm(0,1),\pm(1,-1)\) in the \(1,\omega\) coordinates of the nonsplit or paired split algebra. The triangular torus has four colors for every prime \(p\ge5\). At 5 use the previous \(5\times5\) table. For \(p\ge7\), write \(p=3a+4b\) with \(a,b\ge0\) (every integer from 6 is so representable). On the length-\(p\) circle concatenate \(a\) copies of \(012\) and \(b\) copies of \(0123\). This colors the square of the cycle: every cyclic distance-one and distance-two pair differs, also across block boundaries. Pull back the word by \((x,y)\mapsto x+2y\bmod p\).

**Example.** For \(m/n=7/30\) the endpoint integers \(2n-m=53\) and \(2n+m=67\) are both admissible. The proof uses either prime separately, so this is an exact four-color graph for *all* true unit differences, not only the generators. In general with \(6\mid n\), \(m\equiv\pm5\bmod12\) forces at least one admissible factor by multiplication of the classes \(1,5,7,11\bmod12\), provided the split-denominator condition holds.

## Why the monomial-edge graph works with every denominator

For any even \(n\) and reduced \(m/n\) with \(|m|<2n\), the positive odd numbers \(2n-m,2n+m\) are coprime. If neither had a prime divisor \(p\ge5\), one would equal 1 and the other a power of 3. But their sum \(4n\equiv0\bmod8\) cannot be \(1+3^a\equiv2,4\bmod8\). Choose such a prime \(p\). Then \(\alpha\) again reduces to \(\pm1\), so every specified monomial step \(\omega^i\alpha^j\) reduces to the six rotations of 1, without the global norm argument and without any restriction on inverted primes. If \(p\) splits in \(E\), use the paired map as before. Apply the same four-color torus. For odd denominators and the exact lower bound see the earlier denominator theorem; integral boundary traces are immediate Eisenstein cases. The same monomial argument works for a bank with a shared prime \(p\ge5\) at which each trace is \(1,-1,2,\) or \(-2\): every reduced direction then has order dividing six, lies in the residue field of \(E\), and the paired image respects inverse on each step.

**Hostile check.** Dropping the split-denominator condition does not preserve the six-move conclusion for the full induced graph. Take trace \(1/26\) and \(p=53\), where \(\alpha\) still reduces to \(-1\). The localized ring contains the genuine unit direction \((3+\omega)/(3+\bar\omega)=(8+7\omega)/13\) because 13 splits. Its reduction is \(21+25\omega\), whose sixth power is \(-1+\omega\), not 1. This disproves the six-move argument without its global hypothesis, not four-colorability itself.

## Finite replay

For positive reduced \(m/n\) with even \(n\le250\), there are 12,782 verified endpoint-prime cases for monomial coloring. Among the \(6\mid n\) examples, 1,625 pass the new full-induced condition and 203 of those fail both earlier four-color readouts at 5 and 7. The replay checks the six moves at primes through 251 and the extra split-denominator witness.

```js
const mod=(x,p)=>(x%p+p)%p;
function primes(n) {
 const out=[];
 for(let d=2;d*d<=n;d++) if(n%d===0){out.push(d);while(n%d===0)n/=d;}
 if(n>1)out.push(n);
 return out;
}
function torus(p) {
 if(p===5)return ["01201","20123","12010","01232","23013"];
 let a=-1,b=0;
 for(;4*b<=p;b++)if((p-4*b)%3===0){a=(p-4*b)/3;break}
 if(a<0)throw p;
 const w="012".repeat(a)+"0123".repeat(b);
 return Array.from({length:p},(_,j)=>Array.from({length:p},(_,i)=>w[(i+2*j)%p]).join(""));
}
for(let p=5;p<=251;p+=2)if(primes(p).length===1&&primes(p)[0]===p){
 const T=torus(p),at=(i,j)=>T[mod(j,p)][mod(i,p)];
 for(let i=0;i<p;i++)for(let j=0;j<p;j++)
  for(const [x,y] of [[1,0],[0,1],[1,-1]])if(at(i,j)===at(i+x,j+y))throw [p,i,j];
}
let mono=0,full=0,extra=0;
for(let n=2;n<=250;n+=2)for(let m=1;m<2*n;m+=2){
 if(primes(n).some(p=>m%p===0))continue;
 const P=[...primes(2*n-m),...primes(2*n+m)];
 if(!P.some(p=>p>=5))throw [m,n];
 mono++;
 if(n%6||primes(n).some(p=>p%3===1)||!P.some(p=>[5,7].includes(p%12)))continue;
 full++;
 if(!(n%5&&m%5)&&!(n%7&&[1,2,5,6].some(t=>mod(n*t-m,7)===0)))extra++;
}
if(String([mono,full,extra])!=="12782,1625,203")throw [mono,full,extra];
const mul=([a,b],[c,d],p)=>[mod(a*c-b*d,p),mod(a*d+b*c+b*d,p)];
let v=[1,0];for(let k=0;k<6;k++)v=mul(v,[21,25],53);
if(String(v)!=="52,1")throw v;
```
