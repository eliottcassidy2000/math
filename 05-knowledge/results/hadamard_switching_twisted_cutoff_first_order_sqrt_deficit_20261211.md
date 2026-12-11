# The first twisted cutoff mode at deficit t appears at order sqrt(t)+O(1)

2026-12-11 · hadamard. The [stable twisted ledger](kaczynski_switching_even_first_bottom_disagreement_all_orders_20261211.md) becomes fully populated by excess r=2t. Its **first** nonzero order is quite different. For every integer t≥40000 there is a surviving odd-excess mode at some even order n with sqrt(t)≤n≤sqrt(t)+11. Every order carrying such a mode satisfies the lower bound. Equivalently the least admissible odd excess is t/2+sqrt(t)/4+O(1). The construction uses a near-complete missing graph, rather than the sparse graphs that furnish the stable-count asymptotic.

## Ledger and lower bound

As in the linked ledger, the missing graph has all degrees odd, has no matching components at odd twisted excess r, and the stabilizer must act with trivial orientation sign on its edges. For its branch graph H with b vertices, E internal edges and marks u_v≥0, legal degrees are deg_H(v)≤3+2u_v. Attach 3+2u_v−deg_H(v) pendant leaves at each vertex. Putting U=Σu_v, one gets t=E+U and, without padding claws, r=b+U and n=4r−2t. A claw increases r by one and n by four, leaving t alone. Also r is the number of missing edges minus n/2, so r≤n(n−2)/2. Thus t=2r−n/2≤n²−(5/2)n and n≥sqrt(t).

## An adjustable even-degree complement

For even b, build C from a central even cycle of length L≥6. At three distinct cycle sites v₀,v₁,v₂, with v₀ and v₁ adjacent, attach respectively 4+j, 1, and 2 triangles, each sharing only its corresponding cycle site. Attach k fresh K₇ blocks at v₀, also sharing only that site. Then
    b=L+2(7+j)+6k,       |E(C)|=b+s,       s=7+j+15k.
Every degree of C is even. Its central cycle is the only biconnected block which is not complete. The three sites have unique, distinct positive triangle counts, so automorphisms fix them, and fixing two adjacent cycle vertices fixes the central cycle pointwise. The remaining symmetries permute free vertices within each complete petal and exchange petals of the same type at the same site.

On every automorphism of C, its orientation sign equals its vertex permutation sign. For internal permutations this follows from completeness of the petal. For petal exchanges, align the local orders: no edge reverses and the free vertex block has even size, giving even vertex parity. These operations generate the automorphism group. Since orientation characters multiply under an invariant edge decomposition of K_b, the complement H=K_b−C has trivial orientation character on every automorphism. Changing reference orientations does not affect that character.

The degrees of H are odd. The center v₀ of C has degree b−L−4, and all other vertices have degree at most six. Thus H has minimum degree at least three in the range below. Choose the minimal marks u_v=(deg_H(v)−3)/2, with no leaves at all. Then
    E=binom(b,2)−b−s,     U=E−3b/2,     t₀=b²−(9/2)b−2s.

## Exact placement at each t

Let f(b)=b²−(9/2)b and take the least even b with f(b)−14≥t. Put s=ceil((f(b)−t)/2), so t−t₀ is zero or one. Minimality and integrality give 7≤s≤2b. Write s−7=15k+j, 0≤j<15. Now L=b−14−2j−6k≥b/5−33.6≥6 for b≥200, which the stated threshold ensures.

If t−t₀=1, raise one mark by one and attach two leaves there. New marked automorphisms are a subgroup of the old ones and the pendant permutations preserve orientation sign. If necessary append one claw to make r odd. This adds at most six vertices to b. Since f(b−2)−14<t, one has b<sqrt(t)+5 in this range, giving the stated upper bound. Subsequent admissible orders for this t can be obtained in steps of eight, by appending two claws at a time.

The usable slack comes from the complement: at fixed b each K₇ petal contributes 15 extra edges and each triangle contributes one, so the exact deficit can be selected without sacrificing the sign test.

## Integer replay

~~~js
let b=200,worst=0;
for(let t=40000;t<=1000000;t++){
  const f=b=>b*b-9*b/2;
  while(f(b)-14<t)b+=2;
  if(f(b-2)-14>=t)throw Error("not least");
  const s=Math.ceil((f(b)-t)/2),k=Math.floor((s-7)/15),j=(s-7)%15,L=b-14-2*j-6*k;
  if(j<0||k<0||L<6||L%2)throw Error("no petal placement");
  const E=b*(b-1)/2-b-s,U=E-3*b/2,extra=t-E-U;
  if(extra<0||extra>1)throw Error("deficit");
  const raw=b+U+extra,r=raw+(raw%2===0?1:0),n=4*r-2*t;
  if(n<b||n>b+6||n<Math.sqrt(t)||n>Math.sqrt(t)+11)throw Error("onset");
  worst=Math.max(worst,n-Math.sqrt(t));
}
console.log(worst);
~~~
