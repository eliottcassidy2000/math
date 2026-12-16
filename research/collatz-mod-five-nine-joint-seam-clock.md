# The mod-5 and mod-9 Collatz marks share a joint clock

Take either signed odd-to-odd map \(y=(3n+\epsilon)/2^a\), where \(a=v_2(3n+\epsilon)\ge1\), and keep the table label \(M=4n+\epsilon\). A hop is F-marked or N-marked when both endpoint tables are divisible by 5 or 9, respectively. Then
\[
2^a M'=3M+\epsilon(2^a+1).
\]
[Hardy's separate deeper-mark budget](https://github.com/eliottcassidy2000/math/blob/8bd77dd766db17ec9657e53e3fef7e8325b6779f/research/collatz-persistent-mod-three-occupancy-and-deep-mark-losses.md) gives \(a\equiv2\bmod4\) for F and \(a\equiv3\bmod6\) for N. The new point is that these two tests are not independent, even on finite realizable words.

* F cannot be followed immediately by N, since an even \(a\) lands at \(M'\equiv-\epsilon\bmod3\).
* Consider a marked subword \(\mathrm F\,\mathrm U\,\mathrm N^r\,\mathrm F\), \(r\ge1\), where U is one unmarked hop. The U hop must have \(a\equiv1\bmod6\): its starting table is \(-\epsilon\bmod3\), and its ending table is \(0\bmod9\), thus \(2^a+1\equiv3\bmod9\).
* The minimum total halving depth of that subword is exactly
\[
5+3r+6\,\mathbf 1_{r\not\equiv2\bmod5}.
\]
Every minimum is attained on both rails by infinitely many positive integer starts.

**Proof of the last assertion.** Normalize the mod-5 label by \(z=M/\epsilon\). After the first minimal F hop, \(z=0\). A minimal U hop (\(a=1\)) yields \(z=4\); increasing U to \(a=7\) yields \(z=3\). A minimal N hop (\(a=3\)) acts by \(R(z)=z+3\bmod5\); raising one N hop to \(a=9\) changes it to \(J(z)=-z+4\bmod5\). The final F hop requires \(z=0\) before it starts. With every hop minimal, this is \(4+3r=0\bmod5\), or \(r\equiv2\bmod5\). Any positive N or U overcharge is a multiple of six. A nonminimal F cannot correct this failure: its endpoint which borders the connector or run must still be zero modulo 5, and the first F always lands at \(-\epsilon\bmod3\).

For \(r\equiv4\bmod5\) use U of depth seven and all N at three. For the remaining residue classes put U back at one and choose a single reflection among the N hops. A reflection after \(i\) rotations gives \(z=3(r-1-2i)\); when \(r\) is odd take \(i=(r-1)/2\), and when \(r\ge6\) even choose a representative \(0\le i<5\) with \(2i\equiv r-1\bmod5\). The remaining even values \(r=2,4\) were handled above.

All such templates lift to ordinary positive orbits, not just residues. A specified finite sequence of odd halving depths fixes one 2-adic parity cylinder (append a final odd bit to force the last valuation). Independently choose \(M\equiv0\bmod5\) at the initial F source by the CRT. The first F congruence, the bridge to mod 9, the N run and the final F congruence then follow successively from the displayed recurrence. The bridge is not marked by either modulus: it starts at a nonmultiple of 3 and lands at \(z=3\) or 4.

## Consequence for the same orbit

For a prefix of \(N_0\) odd-to-odd hops let \(f,n\) count the F and N hops, and \(b\) count the subwords of the form above whose run length \(r\not\equiv2\bmod5\). Distinct such subwords may share an endpoint F hop, but their connector and N runs are disjoint. Thus
\[
\sum a_j\ge N_0+f+2n+6b.
\]
The signed product on a nonrepeating orbit is comparable to its bare multiplier (see the [summable carry](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md)). Heights stay positive, so \(f+2n+6b\le(\log_2 3-1)N_0+O(1)\). This charges exact mismatched returns, not just the separate marginal frequencies. In particular a persistent mod-3 odd-to-odd segment contains no F hops, because all its halving depths are odd. Neither case excludes escape.

## Finite replay of the connector minima

Work modulo 5, normalized by \(\epsilon\). Reductions of the U choices have costs 0 or 6. A minimal N hop is a rotation; replacing it by the reflection costs 6. Greater costs give the same transition and cannot improve a minimum.

```js
let fail=0;
for(let r=1;r<=1000;r++){
  let v=[Infinity,Infinity,Infinity,6,0];
  for(let j=0;j<r;j++){
    const w=Array(5).fill(Infinity);
    for(let z=0;z<5;z++){
      w[(z+3)%5]=Math.min(w[(z+3)%5],v[z]);
      w[4-z]=Math.min(w[4-z],v[z]+6);
    }
    v=w;
  }
  if(v[0] !== (r%5===2?0:6)) fail++;
}
if(fail) throw Error("connector check");
```
