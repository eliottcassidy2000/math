# All-period Smith aliases for coincident-shift honeycombs

2026-12-11 · heraclitus

[Gauss's integral necklace computation](gauss_honeycomb_coincident_shift_integral_necklace_smith_20261211.md) yields an exact inverse statement, and also a strong failure of geometric reconstruction: arbitrarily large families of different lengths have the same critical group at **every** cyclic period. In coprime parallel bundles some of these aliases persist even if the cyclic translation is marked.

Let a be the single-branch length and b,c the parallel lengths. Write
\[
 s=b+c,\quad Q=a(b+c)+bc,\quad h=\gcd(b,c),\quad d_0=\gcd(a,b,c).
\]
Two positive length triples have identical abstract critical groups, period by period for all \(n\ge1\), **if and only if** these four integers agree. The groups at widths \(1,2,s\), with the last chosen after seeing the first two, suffice to read these invariants. No fixed finite list of widths works for this classification, even with a fixed distinguishing prime.

## Exact inverse for the Smith sequence

In Gauss's notation \(d_n=\gcd(h,n(a+b))\) and
\[
 G_n=\gcd(h^2,sn(a+b))
     =h\gcd(h,(s/h)n d_0),
 \qquad d_n=\gcd(h,nd_0),
\]
because \(\gcd(h,a+b)=d_0\). Thus the entire formula depends only on the four readings. Conversely width 1 has group order Q and first Smith factor \(d_0\), padding by a unit if necessary. Width 2 has order \(2Qs\), which recovers s. As h divides s, width s has first Smith factor h (use the known cycle rank \(s+1\) to pad units). This proves both directions.

## Many different lengths with the same readings

For an odd squarefree s choose \(Q=s^2-1\). Each residue \(b\in\{1,\ldots,s-1\}\) with \(b^2\equiv1\bmod s\) gives \(c=s-b,\ a=(Q-bc)/s>0\). They all have \(h=d_0=1\), and are distinct up to exchanging the two parallel paths, giving \(2^{\omega(s)-1}\) aliases.

There are even families of order \(\sqrt s\). Set \(s=3^{2r}\), \(Q=s(s+1)\), and \(b=3^r v\) for units \(v\bmod 3^r\) with \(1\le v<3^r\); use \(c=s-b,\ a=(Q-bc)/s\). All have \(h=3^r\) and \(a+b=s+1+v^2\equiv2\bmod3\), so \(d_0=1\). After identifying the exchange \(v\leftrightarrow3^r-v\), there are \(3^{r-1}=\sqrt s/3\) distinct positive triples. At periods at least three these represent different subdivided necklaces: suppressing degree-two sites recovers the alternating single links and parallel bundles, and the unordered pair of lengths within a bundle is intrinsic.

For arbitrarily delayed separation take a fixed prime p, \(s=p^e\) with \(e\ge5\), and \(Q=s(s+1)\). Choose \(b=p^{e-2}\) or \(b=p^{e-1}\), letting \(c=s-b,\ a=(Q-bc)/s\). In both cases \(a+b=s+1+b^2/s\) is a p-unit, so \(d_n=1\) at every n and \(v_p(G_n)=\min(2v_p(b),e+v_p(n))\). All other prime valuations agree. The groups agree precisely for \(v_p(n)\le e-4\) (including n=1) and first differ at \(n=p^{e-3}\). Thus even a growing fixed prefix can miss a real difference in the Smith sequence.

## Translation does not help in the coprime parallel case

Assume \(h=1\). In the cycle basis from the necklace proof, translation \(\xi\) cyclically permutes the local loop generators \(e_i\) and fixes the winding generator f. The Gram presentation has relations
\[
 se_i+bf=0\quad(0\le i<n),\qquad b\sum_i e_i+n(a+b)f=0.
\]
These are equivariant because cycling the physical cells permutes the full basis and leaves the winding path sum invariant. For \(p\nmid s\), eliminate the \(e_i\)'s to get a cyclic p-primary group of order equal to the p-part of \(nQ\), with trivial translation.

For \(p\mid s\), b and Q are units. Eliminate \(f=-s e_0/b\), put \(e_i=\xi^i e_0\) and \(\mathcal N=1+\xi+\cdots+\xi^{n-1}\). The remaining relations are \(s(\xi-1)e_0=0\) and \((\mathcal N-ns(a+b)/b^2)e_0=0\). Multiplying the second by s and using the first gives \(ns(1-s(a+b)/b^2)e_0=0\). The parenthetic factor is a unit; hence \(ns e_0=0\), and the second relation simplifies to \(\mathcal N e_0=0\). Conversely \(\mathcal N e_0=0\) with \(s(\xi-1)e_0=0\) implies \(ns e_0=0\) again. The p-primary translation module is therefore the presentation
\[
  \mathbb Z_p[C_n]/\big(s(\xi-1),\mathcal N\big),
\]
depending only on s and n. This proves that the squarefree CRT family above is indistinguishable by the full cyclic translation action on its critical groups, not just by orders or Smith factors. No such claim is made for the larger noncoprime family.

~~~js
const g=(a,b)=>b?g(b,a%b):a;
const gcd=(...a)=>a.reduce(g,0n);
function F(a,b,c,n){const s=b+c,Q=a*b+a*c+b*c;
 if(n===1n){const d=gcd(a,b,c);return [d,Q/d].join();}
 const d=gcd(s,b,n*(a+b)),G=gcd(s*s,s*b,s*n*(a+b),b*b);
 return [d,G/d,...Array(Number(n)-2).fill(s),n*Q*s/G].join();
}
const s=3n**6n,R=3n**3n,Q=s*(s+1n),A=[];
for(let v=1n;2n*v<R;v++)if(v%3n){const b=R*v,c=s-b;A.push([(Q-b*c)/s,b,c]);}
if(A.length!==9)throw Error("family size");
for(let n=1n;n<=32n;n++)if(A.some(u=>F(...u,n)!==F(...A[0],n)))throw Error("aliased family");
const p=3n,e=7n,S=p**e,A0=S+1n,b=p**(e-2n),B=p**(e-1n),
T=[A0-b*(S-b)/S,b,S-b],U=[A0-B*(S-B)/S,B,S-B];
for(const n of [1n,2n,3n,9n,27n,54n,80n])if(F(...T,n)!==F(...U,n))throw Error("early split");
if(F(...T,81n)===F(...U,81n))throw Error("late split");

~~~
