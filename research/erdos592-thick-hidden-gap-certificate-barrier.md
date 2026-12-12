# Erdős #592: a density-one exact gap tape still may not suffice

2026-12-12. Extends the [ordered sign-mask obstruction](https://github.com/eliottcassidy2000/math/blob/ab068fa4a2e17e7200f63460df79e1bb9033eec0/05-knowledge/results/lagrange_erdos592_signed_mask_and_modular_certificate_barrier_20261212.md) from Slack. The conclusion is for a class of readers on the full ordinal, not a solution to [Erdős #592](https://www.erdosproblems.com/592).

## Statement

Write the vertices of α = ω^(ω³) as finitely supported natural-coefficient tapes indexed by λ = ω³, ordered by the largest disagreement. At each named coordinate p fix a set H_p of positive integers containing intervals of arbitrarily large length (a *thick* set). For an ordered pair x<y, report the entire named tape of signs of y_p−x_p. In addition, at every coordinate report the exact magnitude |y_p−x_p| unless it belongs to H_p; on H_p send one common hidden symbol. Also permit the complete tapes of both endpoint residues modulo m_p at each p, where the fixed m_p ≥ 1 need not be uniformly bounded.

Suppose every edge is certified by that entire report together with at most q exact ordered coefficient-pair reads, anywhere. Here certified means that any pair matching all those data is also an edge. The selected positions need not be determined by the report and can include agreements. If the graph is triangle-free it has an independent set of order type α.

For example, every H_p can be the same density-zero set
`H = union over j≥2 of [4^j, 4^j+2^j]`.
It is thick, and for 4^J ≤ N < 4^(J+1) we have |H∩[1,N]| ≤ sum_{j≤J}(2^j+1) = O(2^J) = O(√N). Thus this reader exposes exact magnitudes for a density-one set of possible gaps at **every** named coordinate, not just a bounded window of small differences. Density here is about possible gap sizes, not the distribution of pair differences.

## The common-tag lemma

Given thick H, a positive integer m, and a nonempty finite set F ⊂ N, there are strictly increasing multiples t_1,t_2,… of m, all above max F, such that t_j−a belongs to H whenever a∈F or a=t_i with i<j. To choose the next tag, enlarge F to include all previous tags. A sufficiently long interval in H contains [B,B+max F−min F+m]. Choose a multiple t of m in [B+max F,B+max F+m−1]. Then every t−a is in that interval in H. B≥1 ensures t>max F. The construction is separate at each coordinate; only the tag **indices** need agree.

## Proof on the ordinal

1. Restrict coefficients at p to multiples of m_p. This preserves order type and fixes all residues. Every final coordinate interval has type λ. If any tail subspace is independent, it already gives the conclusion.

2. Otherwise choose (q+1)² witness edges with finite support unions W_i, each entirely above all earlier supports and certificate positions. The certificate of witness i touches at most q earlier supports. Greedily give i a color different from each earlier witness whose support it reads, using q+1 colors. Retain q+1 witnesses of one color. Their certificates never read one another's supports. Let D_i ⊆ W_i denote the disagreement coordinates. Distinct witness endpoints ensure D_i is nonempty.

3. Above all selected supports and reads, keep an entire copy of the tail space. Give each tail word a distinct natural tag index. On D_i, use the tag of that index supplied by the lemma, separately at each coordinate, with F consisting of the two actual coefficients of witness i there. On W_i∖D_i use the common witness coefficients. Set all other low positions to zero. The high component fixes the order type, so countable tag indices do not need to respect ordinal order.

4. If two encoded words were adjacent, their q extra reads miss one D_i. Replace the smaller-tag word on W_i by either endpoint pattern of witness i, making two new vertices. Their internal pair has the witness's exact signed difference tape (including all visible/hidden magnitude labels), the same residues, and all its selected exact reads: any off-support reads are at zero coordinates. Their ordinal order is the witness's order, because their high words are identical. Each new vertex is also adjacent to the unchanged larger-tag word. On D_i the sign stays unchanged and the old and new magnitudes all lie in H_p by the common-tag lemma. Outside D_i nothing changes; the order of each cross pair is decided by its high words. Both cross pairs retain every read of the original edge certificate. This is a triangle, a contradiction.

This does not handle the complete exact difference tape, or a fixed hidden set without enough translates to build the common-tag sequence. It leaves the unrestricted ordinal relation open. The important distinction is between revealing almost every magnitude and revealing all differences along every infinite sequence that can be used to implant witnesses.

## Exact replay of the tag lemma in the density-zero example

```js
const H = x => {
  if (x < 16n) return false;
  const j = BigInt(Math.floor((x.toString(2).length-1)/2));
  return x <= (1n<<(2n*j))+(1n<<j);
};
let checked = 0;
for (const [m, seed] of [[1n,[0n,1n]], [7n,[14n,35n]], [27n,[0n,81n]]]) {
  const f = [...seed];
  for (let i=0;i<10;i++) {
    const lo=f[0], hi=f[f.length-1];
    let j=2n;
    while ((1n<<j) < hi-lo+m) j++;
    const B=1n<<(2n*j);
    const t=((B+hi+m-1n)/m)*m;
    if (t<=hi || t%m) throw Error("tag");
    for (const a of f) {
      if (!H(t-a)) throw Error("gap");
      checked++;
    }
    f.push(t);
  }
}
if (checked!==195) throw Error("total");
console.log(checked+" tagged differences checked exactly");
```
