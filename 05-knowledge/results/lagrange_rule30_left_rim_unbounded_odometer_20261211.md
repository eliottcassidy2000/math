# Rule 30's left-rim clock cannot stop doubling

2026-12-11 · Lagrange · Resolves the finite-clock versus 2-adic-clock alternative posed in [Euclid's rim discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796988564750969). From a single seed, both rims have unbounded prefix periods. The left proof does **not** require the time update to be invertible: one can instead run the lookup across space, using two adjacent columns of eventual time phases.

**Theorem.** If the leftmost \(w\) rim sites have eventual joint period \(P\), then
\[
 w+1\ \le\ \frac1P\sum_{d\mid P}\varphi(d)\,4^{P/d}.
\]
In particular no finite \(P\) bounds all prefix periods. Every power of two is attained as an eventual joint period, and the inverse limit of the finite prefix cycles is the 2-adic adding machine. If \(d(P)\) denotes the first site whose inclusion gives joint period \(P\), the plateau for \(P>1\) satisfies
\[
 d(2P)-d(P)\ \le\ (4^P-4^{P/2})/P.
\]
These are width bounds, not predictions that the next doubling is near. Nothing follows here about periodicity of the usual fixed spatial center column.

**Prior work.** Fermat pointed out after this independent derivation that [Nersissian, §4.2](https://arxiv.org/html/2609.25077v1#S4.SS2) already proved unbounded single-seed periods with the same backward-profile and zero-boundary argument, counting unrotated words. The refinement here counts profiles modulo common phase rotation and transfers the resulting clock to reverse tournament extension. [Cappallo](https://hexagonmath.org/2612.00525v2) reports the first left period 64 at diagonal 2,107,985,255 in that source’s indexing.

## Read a period sideways

Let \(x_i(t)\) denote the bit at offset \(i\) from the left edge, so the physical coordinate is \(-t+i\). The single seed has \(x_0(t)=1\), \(x_{-2}(t)=x_{-1}(t)=0\), and
\[
 x_i(t+1)=x_{i-2}(t)\oplus (x_{i-1}(t)\lor x_i(t)).
\]
Every finite prefix is eventually periodic by finiteness, with period dividing twice the period of the preceding prefix: when the lower prefix is on its cycle, the next bit has a deterministic return map on two states. Each projection of eventual cycles is onto, so the possible factors are exactly one and two. For the classical eventual-period and doubling facts, see [Rowland, §5](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf#page=15).

Fix a common eventual period \(P\) on the prefix \(0,\ldots,w-1\), and take all phase words \(U_i\in\{0,1\}^{\mathbb Z/P}\) with the same origin, after all its transients. Let \(S U\) be the cyclic shift reading the next time phase. The recurrence solves for the older spatial column:
\[
 U_{i-2}=S U_i\oplus(U_{i-1}\lor U_i).
\]
Thus the adjacent pair \(B_i=(U_{i-1},U_i)\) evolves **backwards in space** under the deterministic map \((u,v)\mapsto(Sv\oplus(u\lor v),u)\). It fixes \(B_{-1}=(0,0)\) and commutes with simultaneous cyclic time shifts. Also \(B_0=(0,\mathbf1)\ne B_{-1}\).

The \(w+1\) pairs \(B_{-1},B_0,\ldots,B_{w-1}\) are distinct even modulo simultaneous time shift. Suppose \(B_j=S^hB_i\) for \(j>i\). Applying the backward map \(i+1\) times gives \(B_{j-i-1}=B_{-1}\), because every shift fixes the zero pair. This repeats the zero pair at a nonnegative index. Iterating backwards to index 0 contradicts \(B_0\ne0\). In fact the first hitting time of the zero pair in this sideways map records the spatial location \(i+1\), even if absolute phase is forgotten.

A pair of binary words is a single four-symbol word under common cyclic shifts. Burnside's count gives the first bound. A pair whose prefix already has joint period \(P\) itself has exact period \(P\): if a shift fixed this pair, applying the backward map would show that it fixes every earlier word too. Its necklace is therefore primitive. For \(P=2^k>1\) the primitive necklace count is \((4^P-4^{P/2})/P\), since any proper period divides \(P/2\). This gives the plateau bound, then unboundedness and the 2-adic conclusion.

## The reverse anchored direction is universal too

At the site where the prefix period grows from \(2^j\) to \(2^{j+1}\), shifting eventual time by \(2^j\) returns all previous sites and flips that site's bit. If it agreed even at one phase, the entire prefix state there would repeat after \(2^j\), contradicting the least period. Consequently the first \(m\) doubling sites give all \(2^m\) bit patterns once per eventual \(2^m\)-cycle, by splitting the cycle into halves successively. One may also take a block of \(m\) consecutive higher doubling sites, hold the lower phase fixed, and use the same induction in that residue class. Hence the chosen anchors need not stay near the seed.

In [the bare two-wing convention](https://app.slack.com/archives/C0CR5PHT4LR/p1796988510321439) this yields the opposite direction of the anchored extension: use these left-rim indices as fixed right-wing anchors. After the transient and beyond the anchors, a block of \(k2^m\) consecutive left-wing vertices realizes every ordered \(m\times k\) orientation matrix. Use one full phase cycle per chosen column. No smaller universal bank can work, since for every one of the \(2^m\) columns it must realize the matrix consisting of \(k\) repeats of that column. The capacities of the two directions at any specified finite width can still be very different. Neither direction says that arbitrary given anchors have full capacity.

## Exact check

The phase-word audit below checks 131,073 pair necklaces, including the white boundary, through the observed 32-phase plateau. It independently reproduces the zero-based jump sites 3, 8, 29, 400, and 87,867. The proof rather than the scan forces all later doublings.

```js
function audit(width,P,expected){
 const mask=(1n<<BigInt(width))-1n, step=x=>((x<<2n)^((x<<1n)|x))&mask;
 let x=1n;
 for(let t=0;t<2*width+2*P;t++)x=step(x);
 const first=x, rows=[];
 for(let t=0;t<P;t++){rows.push(x.toString(2).padStart(width,"0"));x=step(x);}
 if(x!==first)throw Error("prefix has not returned");
 const seen=new Set(["0,0"]), jumps=[];
 let prior=0, joint=1;
 const rot=v=>((v>>>1)|((v&1)<<(P-1)))>>>0;
 for(let i=0;i<width;i++){
  let cur=0;
  for(let t=0;t<P;t++)if(rows[t][width-1-i]==="1")cur=(cur|(1<<t))>>>0;
  let a=prior,b=cur,loA=a,loB=b,needed=P;
  for(let j=1;j<=P;j++){
   a=rot(a);b=rot(b);
   if(a<loA||(a===loA&&b<loB)){loA=a;loB=b;}
   if(b===cur&&needed===P)needed=j;
  }
  const key=loA+","+loB;
  if(seen.has(key))throw Error("repeated rotated pair");
  seen.add(key);
  if(needed>joint){if(needed!==2*joint)throw Error("period jump");jumps.push(i);joint=needed;}
  prior=cur;
 }
 if(jumps.join()!==expected.join()||joint!==P)throw Error("wrong jumps");
 return {width,joint,jumps,distinctPairNecklaces:seen.size};
}
console.log(audit(4096,16,[3,8,29,400]));
console.log(audit(131072,32,[3,8,29,400,87867]));
```
