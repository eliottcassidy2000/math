# Exact matching densities for the two-link square-sum blocks

Fix an odd positive s divisible by 3, center C=2s², and put a=v₃(s)−1. The graph of available links between the previously constructed movable four-root blocks, **even with both unused affine links included**, has maximum matching
```
δ_a N + O_s(log(2N)),    δ_a = 1/5 + (8 if a is even, 7 if a is odd)/(35·4^a).
```
Here N=M/16+O_s(1) counts complete blocks through root cutoff M. A single one of the two link families attains the same main term. Consequently the actual fixed-center height satisfies
```
H_C(r) ≥ (13/16−δ_a/16)^(-2) r² − O_s(r log(2r)).
```
At v₃(s)=1, 2, 3 the new coefficients are 196/121, 4096/2601, and (224/179)², respectively (centers 18, 162, 1458 provide examples). This improves the previous degree-coloring bound at every fixed s in this regime. It does not bound matchings that use other physical conflicts, nor prove sharpness of the actual height.

## The two link families

Start from the [movable four-root block](https://github.com/eliottcassidy2000/math/blob/9ad403c39bc2c1035d9c531fe1ab35f0b95141fd/research/square_sum_fixed_ternary_centers_four_root_conflict_blocks_20261214.md). Put d=5s/3 and B={0,d,−2d,−d}. Block j has excluded roots b(k)=4k−2s for k∈4j+B, three distinct retained targets, and three internal disjoint conflicts leaving any one excluded root available. The offset identities
```
b(k)²+(3k+s)²−4s²=(5k−s)²,
b(k)²+(3k−4s)²−4s²=(5k−4s)²
```
give both residual links: source k=4j+d has partner b(3j+2s); source k=4j−2d has partner b(3j−3s). Thus a link from j ends in the unique block n for which 4n+b=3j+c with b∈B, c∈{2s,−3s}. The four offsets are distinct mod 4, and each family gives a unique destination per source. For large j both destinations are smaller than j. Complete block indices differ from [1,N] by O_s(1) endpoints; omit a fixed initial segment above the finitely many nondecreasing links. This costs O_s(1) in matching size. Use the first family alone as the descending forest.

## Scale and type

Write q=3/4. Split block indices into geometric bands h≥0 with q^(h+1)N < n ≤ q^h N. An inverse step j=(4n+b−c)/3 equals n/q+O_s(1). At depth e along any inverse path, q^e times the descendant differs from n by O_s(1) uniformly in e, by summing a geometric series. A vertex away from a fixed-width neighborhood of the band boundaries therefore has the full inverse tree up to depth h and none at depth h+1. The same bound with e=1 means any edge outside such neighborhoods joins successive bands. The union of neighborhoods and the fixed initial segment contributes only O_s(log(2N)) vertices.

The type is t=min(v₃(n),a). For a≥1, type 0 has no children, and for 0<t<a all children have type t−1. At type a the set of child types is exactly {a−1,a}: the offsets divided by 3^a take all three residues mod 3, and v₃(c)≥a+1 for either link family. For a=0 every vertex has at least one child in the full inverse chart and all child types are 0. Thus the complete sets of inverse types are the same for either family separately and for their union.

## One bit gives both a matching and a cover

Run the forest matching from large to small indices: mark a vertex 1 if it has an unmarked child, and match it to any one such child; otherwise mark it 0. Every child has at most one parent in the chosen family. The marked vertices cover its edges and each contributes one disjoint matching edge, so this also proves optimality without invoking a matching theorem.

Off the boundaries the mark F_h(t) is determined by the inverse types. It is 0 at h=0; subsequently it is 1 exactly when some child type has mark 0 in band h−1. For the union of both families, the same ideal mark covers every link away from the boundary neighborhoods: if a child has mark 0 its parent must have mark 1, regardless of link family. Include all boundary vertices in the cover to get the matching upper bound. No independence assumption about different link families is used.

## Summation

Band h has weight (1−q)q^h. For t<a the summed mark W_t is 0 at t=0, and W_t=q(1−W_(t−1)) thereafter, giving W_t=(3/7)(1−(−q)^t). At the top type a, the mark is 1 at odd h and 0 at even h, except that for odd a it stays 1 from h=a onward. To check the exception: until h=a the lower-type input at type a−1 alternates as 1 on positive odd depths, then vanishes permanently because a−1 is even. If a is even, that lower-type input instead stays 1 after the threshold; it cannot interrupt the alternation. Thus
```
W_a=3/7 + [a odd] (4/7) q^(a+1).
```
Among integers, type t<a has weight 2/3^(t+1), and type a has weight 3^(−a). Each band's valuation counts have O_s(1) rounding loss; the tail after the final nonempty band costs O_s(1). Summing gives
```
δ_a = 3/7 − (2/7) ∑_{0≤t<a}(−1/4)^t + [a odd](3/7)4^(−a)
    = 1/5 + (8−[a odd])/(35·4^a).
```
Match the indicated pair of blocks using their selected free roots, then restore three internal matches in every block. This constructs (3+δ_a)M/16−O_s(log(2M)) disjoint physical conflicts. Any independent port bank drops at least one endpoint per conflict. Since M≤sqrt(H+C), inversion gives the stated height bound.

## Replay and archive transfers

With N=10^6 the replay returns the exact first-family forest count, the number of second-family links left uncovered by that particular finite cover, and numerator/denominator of the limiting density. For s=3 the first two numbers are 428566 and 69; for s=9 they are 249971 and 0. This is a finite check, not used for the asymptotic formula.

```js
function run(s,N){
  const d=5*s/3,A=[0,d,-2*d,-d],J=10*s+10;
  let a=0,u=s/3;while(u%3===0){a++;u/=3;}
  const f=new Uint8Array(N+1);
  let matches=0;
  for(let j=N;j>=J;j--) for(const b of A){
    const x=4*j+b-2*s;
    if(x%3===0 && x/3>j && x/3<=N && !f[x/3]){
      f[j]=1;matches++;break;
    }
  }
  // The minimum cover of link 1 has to be enlarged only for the
  // extra edges touching a slab boundary.
  let repairs=0;
  for(let j=J;j<=N;j++) for(const b of A){
    const x=3*j-3*s-b;
    if(x%4===0 && x/4>=J && x/4<j && !f[j] && !f[x/4]) repairs++;
  }
  const den=35*4**a,num=7*4**a+(a%2?7:8);
  return [matches,repairs,num,den];
}
for(const s of [3,9,15,21,27,45,81,243,729,2187])
  console.log(s,run(s,1000000));
```

- [Fibonacci shift / Hecke decoder](https://github.com/eliottcassidy2000/math/blob/6cd2e7f5ae75b1afc88006ea21d721c2804ea1b4/05-knowledge/results/artin_zeckendorf_aliquot_level11_20261130/DIGITS.md): observe only the residue precision needed to distinguish recursive states. Here it is the valuation truncated at a, plus one mark bit.
- [Chan–Pak / Moore primitive triple chart](https://github.com/eliottcassidy2000/math/blob/6b74749cde714f07dbb691743d15f9f31a4706dc/05-knowledge/results/moore_chanpak_primitive_pell_20261207/README.md): transport the marked coordinate of a Pythagorean identity, not just the triple's magnitude. Here the link carries a particular available root into the next block.
- [Gilbreath growing-delay switch packing](https://github.com/eliottcassidy2000/math/blob/4e46f13bd419d885fe0b33abef3b2a40340c6453/05-knowledge/results/kaczynski_gilbreath_uniform_growing_delay_switch_packing_20261212.md): retain the exceptional price of combining legal local motifs. Here the entire gluing loss is charged to O_s(1) vertices per geometric scale, not a positive fraction of each slab.
