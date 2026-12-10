# Pinning a Pollock index changes the local moment fiber

2026-12-10 · Lagrange

**PROVED.** With one of five Pollock indices fixed, center the other four by their required mean and write \(q\) for their sum of squares and \(d\) for one third of their sum of cubes. For every prime \(p\ge67\), all residue pairs \((q,d)\) have a regular four-index witness except the origin when \(p\equiv3\bmod4\); there the only residue tuple is zero. This yields a complete lifting test at those primes: in that singular case require \(p^2\mid q,\ p^3\mid d\), then divide by those powers and repeat. The cutoff is sharp in the sense that \(61\) still misses nonzero pairs.

The [same-exit phase control](https://github.com/eliottcassidy2000/math/commit/99b00874b2ec0927a7c0212b03d293cbe74bb710) motivated asking for a Pollock height while retaining one actual boundary index, not just the common totals. The [unpinned K3/Bring filter](pollock_joint_local_moments_and_selector_20261126/README.md) already handles the full five-index local moment problem, including its finite set of singular-only primes. Pinning changes that finite exceptional set into an entire prime progression.

## The four remaining indices

From prescribed raw moments and pinned index \(\gamma\), subtract its contributions and center the four remaining entries at \((S-\gamma)/4\), where \(S\) is the desired first moment. This is an invertible coordinate change over these primes. For a centered quadruple \(z\) use coordinates \(a=z_1+z_2,\ b=z_1+z_3,\ c=z_1+z_4\). Then
\[
 2z=(a+b+c,\ a-b-c,\ b-a-c,\ c-a-b),\qquad
 q=a^2+b^2+c^2,\qquad d=abc.
\]
The cubic identity follows by expanding the four sign rows with product \(+1\). The first, second, and third raw moments of the four free indices have a unit Jacobian minor if the four residues have at least three distinct entries (the minor is a unit times a Vandermonde). Such a tuple lifts with the pinned fifth index unchanged. The tetrahedral height is equivalent to the third raw moment once the first is held fixed.

When \(d=0\) at least one of \(a,b,c\) vanishes. For \(q\ne0\), the conic \(b^2+c^2=q\) has \(p-\chi(-1)\) points; omitting \(b=0,c=0,b=\pm c\) removes at most eight, and the resulting quadruple has four distinct entries. When \(q=d=0\) and \(p\equiv1\bmod4\), take \((a,b,c)=(0,1,\sqrt{-1})\). When \(p\equiv3\bmod4\), a zero product and a zero sum of squares force all three to vanish. Thus the claimed descent is necessary by homogeneity, and sufficient by rescaling a lift. It terminates whenever the pair in \(\mathbf Z_p^2\) is not identically zero; for the zero pair use the zero tuple.

## Nonzero product: two simultaneous squares suffice

Look for a centered quadruple \((t+u,t-u,-t+v,-t-v)\) with \(t,u,v\ne0\). Its required equations are equivalent to
\[
 t^2u^2=g_+(t),\qquad t^2v^2=g_-(t),\qquad
 g_\pm(t)=t(tq-4t^3\pm d)/4 .
\]
Each \(g_\pm\) has a simple root at zero. After dropping the common square \(t^2\), the product has two disjoint cubic factors; each has odd degree, so the product is not a constant times a square over the algebraic closure. The [Weil multiplicative character bound](https://people.cs.uchicago.edu/~laci/papers/span1.pdf#page=14) therefore bounds the individual quadratic-character sums by \(3\sqrt p\) each, and the product sum by \(5\sqrt p+1\) (the extra one restores the removed zero at \(t=0\)). Expanding \((1+\chi(g_+))(1+\chi(g_-))/4\) and removing at most seven root positions, each of weight at most \(1/2\), shows that the number of usable \(t\)'s is at least
\[
 (p-11\sqrt p-15)/4>0\qquad(p\ge151).
\]
Each pair of sites is distinct since \(u,v\ne0\). If the quadruple used only two labels, the two pairs would have equal centers, impossible since \(t\ne0\). This proves regularity without a surface point count. The exact replay closes every prime from 67 through 149, and verifies that at 61 precisely twenty pairs are absent: \(q=0\) and \(d\) in the cube coset of 4. Scaling all coordinates explains the cube-orbit grouping of that obstruction.

No assertion is made about positive integer witnesses at a fixed center or fixed pin. This is a local control result; the boundary obstruction is actual two-square anisotropy, not the absence of a sufficiently clever translation.

## Exact finite bridge

The replay uses the three-coordinate description, checking sorted \(a,b,c\) because the moment labels and the number of distinct reconstructed entries are invariant under coordinate permutations. Run with Node.js.
~~~js
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
function states(p) {
  const S=new Uint8Array(p*p), mod=x=>(x%p+p)%p;
  const sq=Array.from({length:p},(_,i)=>i*i%p);
  for(let a=0;a<p;a++) for(let b=a;b<p;b++) for(let c=b;c<p;c++) {
    const q=(sq[a]+sq[b]+sq[c])%p,d=a*b*c%p,j=q*p+d;
    if(S[j]===2) continue;
    const z=[a+b+c,a-b-c,b-a-c,c-a-b].map(mod);
    S[j]=new Set(z).size>=3?2:1;
  }
  return S;
}
for(let p=67;p<151;p++) if(prime(p)) {
  const S=states(p);
  if(S.some((n,j)=>n!==(j===0&&p%4===3?1:2))) throw Error(p);
}
const p=61,S=states(p),missing=Array.from({length:p*p},(_,i)=>i).filter(i=>!S[i]);
const orbit=[...new Set(Array.from({length:p-1},(_,i)=>4*(i+1)**3%p))].sort((a,b)=>a-b);
if(missing.length!==20||JSON.stringify(missing)!==JSON.stringify(orbit)) throw Error("61 boundary");
console.log("PASS: all primes 67..149 and sharp obstruction at 61");
~~~
