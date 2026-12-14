# Joint sign/gap edits at the dyadic wall midpoint: an exact Pareto law

This combines the two metrics in the [last-black minimum-edit certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/de93f7dc3d1161c6051b6b6e2d0f5e287008a459/cards/marked-ray-escape/gilbreath-last-black-minimum-edit-decoder.md) without independently changing two copies of the prime tape. A sign edit induces exactly the corresponding adjacent gap XORs. We charge both outcomes on the *same* corrected sign tape, at nonnegative prices \(a,b\). The finite certificate is about parity, not a condition on integer heights.

## One seam is the only tradeoff

Take \(2M\) sign bits \(c_0,\ldots,c_{2M-1}\) at a dyadic \(M\ge2\), with the anchor \(c_0\) pinned. Set \(s=M-1\). For the first \(2M-1\) wall sites, demanding white at all depths \(>s\) is the union of two possible sign relations
\[
 \widetilde c_{i+M}=\widetilde c_i\oplus\tau,\qquad 0\le i<M,\quad \tau\in\mathbf F_2.
\]
Demanding in addition that \(s\) itself is black selects exactly \(\tau=1\).

Indeed the reversed sign polynomial \(R=A+X^M B\) has \((1+X)\)-valuation at least \(2M-2-s=M-1\). This is equivalent to \(A+B\) divisible by \((1+X)^{M-1}\), since \(X^M=1+(1+X)^M\). As \(\deg(A+B)<M\), it is either zero or \((1+X)^{M-1}=1+X+\cdots+X^{M-1}\). The latter option has valuation exactly \(M-1\). This is exactly the sign-index offset in the previous note, not the superficially different half-gap polynomial of length \(2M\).

For one twist \(\tau\), put
\[
 k_i=c_i\oplus c_{i+M}\oplus\tau,\quad
 W=\sum k_i,\quad T=\sum_{i=0}^{M-2}(k_i\oplus k_{i+1}),
\]
and let \(L\) be the length of the final constant run of \(k\). The joint optimum is
\[
 aW+bT+
 \begin{cases}
   b,& k\equiv1,\\
   \min(b,2aL),& k_0=1,\ k_{M-1}=0,\\
   0,&\text{otherwise}.
 \end{cases}
\]
For a white suffix alone take the minimum over twists; for exact last black use the twist-one formula.

**Proof.** Let \(e_i\) be the sign edit flag in the first half; the flag in the other half is \(e_i\oplus k_i\). The joint sign cost of that pair is the constant \(a\) for \(k_i=1\), or \(2ae_i\) when \(k_i=0\). The two internal gap edits above adjacent indices \(i,i+1\) have combined cost \(b\) when \(k_i\ne k_{i+1}\), and \(2b(e_i\oplus e_{i+1})\) otherwise. Across the physical middle seam the extra flag is \(e_{M-1}\oplus k_0\), since \(e_0=0\). Thus the first and second costs base out at \(aW+bT\); their runs decouple except for the pinned first and charged last point. When \(k\equiv1\), satisfying the seam by a change costs at least \(2b\), so pay \(b\). When \(k_0=1,k_{M-1}=0\), one can leave the last run alone and pay \(b\), or flip the whole length-\(L\) run and pay \(2aL\); a proper terminal subrun would pay at least \(2b\) on its own boundary. Otherwise one can satisfy the seam at no extra price, either with zeros or with a constant uncharged terminal one-run disjoint from the anchor. This also describes all potentially Pareto-undominated choices.

## Million-sign example and replay

At \(2M=1,048,576\) actual odd primes the untwisted comparison has \(W=262040\), \(T=258101\), \(k_0=1\), \(k_{M-1}=0\), \(L=1\). The twisted comparison has \(W=262248\), the same \(T\), and no extra seam charge. Therefore:
- white suffix: exactly two Pareto points, \((262040,258102)\) and \((262042,258101)\) in the coordinates (sign edits, induced half-gap edits);
- exact last black: Pareto point \((262248,258101)\).

This isolates the one-gap cost of using the sign-optimal correction. The independent half-gap test in the earlier note has a different endpoint convention; agreement on its minimum for this cutoff does not justify adding its cost. These finite numbers were obtained by sieving odd primes through 17,000,000 and scanning the two paired halves. A direct replay scan is:
```js
const m=1<<19, X=17000000, bad=new Uint8Array((X>>1)+1), c=new Uint8Array(2*m);
for(let p=3;p*p<=X;p+=2)if(!bad[p>>1])for(let j=p*p;j<=X;j+=2*p)bad[j>>1]=1;
let n=0;for(let p=3;p<=X&&n<2*m;p+=2)if(!bad[p>>1])c[n++]=(p>>1)&1;
if(n!==2*m)throw Error("not enough primes");
let w=0,t=0,L=0,first=c[0]^c[m],last=first;
for(let i=0;i<m;i++){let x=c[i]^c[m+i];w+=x;t+=x^last;L=x===last?L+1:1;last=x;}
if([w,t,first,last,L].join()!=="262040,258101,1,0,1")throw Error("midpoint");
```

## Exact unequal-cost extension close to the midpoint

For arbitrary nonnegative costs per sign and gap, any fixed relation \(\widetilde c_{i+M}=\widetilde c_i\oplus\tau_i\) leaves a two-state nearest-neighbor cost for the first-half edits. The anchor fixes \(e_0\), so the middle seam is a terminal unary cost. Dynamic programming is linear in \(M\) for one twist word.

For a nearby last-black exponent \(v=M-d\), the permissible differences \(A+B\) belong to a length-\(M\) polynomial subspace of dimension \(d\). Enumerate those \(2^d\) difference patterns (or the exact-valuation coset) and run the two-state chain once per pattern. For \(v=M+d\), the halves agree, and the common polynomial must have its first \(d\) Taylor coordinates at 1 equal to zero. Carry their \(d\)-bit syndrome as another coordinate in the same chain. To enforce an exact last black just append the next Taylor bit, pinned to 1. Both sides admit exact \(O(M2^{d+1})\) cost operations. Hence the nearby nonlinear cost transfer need not throw away the physical adjacent XORs.

## Archive transfers

- [The arbitrary-width K4 inverse](gilbreath_contact_k4_inverse_arbitrary_width_joint_probe_cost_20261213.md): retain the two shared inputs long enough to charge the actual XOR on their edge.
- [The 998001 complement lift](../05-knowledge/results/decimal_998001_complement_lift_and_digit_cubes_20261209.md): the complemented half is part of the arrangement, not extra independent data.
- [Triangle–square coherent metagraph probes](../05-knowledge/results/metagraph_triangle_square_coherent_probes_20261203/README.md): component counts can agree while the reflected seam sees a remaining direction; here the entire midpoint tradeoff is one charged seam.
