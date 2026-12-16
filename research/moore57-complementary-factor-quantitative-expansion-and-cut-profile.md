# A conditional Moore-57 probe factor expands every shore

Assume a degree-57 diameter-two Moore graph G exists. Take **any** perfect matching and **any** decomposition of its complement into two 28-factors. Add the same matching to both to obtain F₁,F₂. At least one of the two has
```
|δ_F(S)| ≥ (7113/1625) |S|    for 0 < |S| ≤ 1625.
```
In particular, all its bisections have at least 7,113 crossing edges. Its minimum cut when both shores have size at least three is **exactly 83**. The expansion constant is a guaranteed lower bound, not a claim of optimality.

This sharpens the [complementary-factor 56-cut exclusion](moore57-complementary-factors-arbitrary-cut-budget.md). The input spectrum, equivalently the eigenvalues 0,50,65 of the Laplacian on the 3,250-vertex graph, follows from the [Hoffman–Singleton Moore identity](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf): A²+A=56I+J. For perfect matching and factor decomposition see the [preceding factor argument](https://github.com/eliottcassidy2000/math/blob/628201af7c6a2da64d6ede1a8a50cf29da4afe99/research/heraclitus_moore57_single_vertex_general_odd_degree_fault_budget.md). The incidence-XOR naming is the same as in the [physical cut atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cut-codes/physical-cut-detection-one-lie-petersen.md), but here the XOR is applied to two whole vertex shores before edge counting.

## The overlap tax

Write c(S)=|δ_G(S)|. The number of edges crossing both S and T is
```
[c(S)+c(T)−c(S△T)]/2.
```
Every shared crossing belongs to one or both of F₁,F₂. If S and T violate the proposed expansion in F₁ and F₂ respectively, then
```
[c(S)−2 c_F₁(S)] + [c(T)−2 c_F₂(T)] ≤ c(S△T).
```
This charges both opposite pairs of the old 2×2 table together. It does not require finding one large pair of opposite entries.

## Uniform upper bound: 52,800 edges in any cut of G

Let z be the ±1 shore word and m its mean. Write z=m·1+z₇+z₋₈ in adjacency eigenspaces. Then
```
4 c(S) = 65 N(1−m²) − 15||z₇||²,     N=3250.
```
When |m|≥1/65 this already gives c(S)≤52800. Otherwise let r=(A+8I)z. Every coordinate of r is an odd integer since the graph has odd degree, and its mean is 65m. So E(r_i²)≥1 and
```
225 ||z₇||² = ||r−65m·1||² ≥ N[1−(65m)²].
```
Substitution gives a quadratic upper bound increasing in m² over 0≤m²≤1/65². At the endpoint it is exactly 52,800 after dividing by four. This parity refinement uses the coordinatewise oddness, not just rounding the usual spectral bound 52,812.5.

## Verify the expansion at each candidate size

For s=|S|, the Laplacian lower bound gives c(S)≥50s(N−s)/N. Round that lower bound up to the next integer of parity s, obtaining L(s). Every factor cut also has parity s, and removing a 28-regular complement loses at most 28s cut edges. A putative bad factor cut is at most C(s), the largest integer of parity s strictly below 7113s/1625. Discard s if L(s)−28s>C(s). Over all remaining sizes the minimum of L(s)−2C(s) is 26,410 for even s and 26,403 for odd s. Thus the left side of the overlap tax is always at least 52,806, exceeding the uniform 52,800 upper bound. This proves one of the two factors satisfies the claim for **all** shores.

For the exact restricted minimum, any three-vertex shore spans at most two factor edges (a Moore graph has no triangles), so the cut is at least 3·29−4=83; take a two-edge path for equality. For 4≤s≤18, the elementary bound 22s−s²/65 exceeds 83. For s≥19 through the half-board, the proved expansion gives more than 83. The same factor's ordinary minimum cut is 29, and its minimum for both shores of size at least two is 56 (adjacent pair). The graph existence problem is unchanged.

```js
const N=3250, a=7113, b=1625;
const v=[Infinity,Infinity],at=[];
for(let s=1;s<=N/2;s++){
  let cap=Math.floor((a*s-1)/b);
  if((cap-s)%2!==0)cap--;
  let low=Math.ceil(50*s*(N-s)/N);
  if((low-s)%2!==0)low++;
  if(low-28*s>cap)continue;
  const t=low-2*cap,j=s%2;
  if(t<v[j]){v[j]=t;at[j]=[s,cap,low];}
}
if(v[0]!==26410||v[1]!==26403)throw Error("minimum");
for(const x of v)for(const y of v)if(x+y<=52800)throw Error("bad pair");
console.log(v,at);
```

## The same factor has a pointwise profile

In fact one of the two factors has c(S)−2c_F(S)≤26400 simultaneously for every S. If not, choose a shore with deficit >26400 in each factor; the overlap tax contradicts the uniform bound of 52800. The argument only requires the two 29-factors to cover G. With L(s) as above the chosen factor then satisfies

```
c_F(S) ≥ max(L(s)−28s, (L(s)−26400)/2), rounded up to parity s.
```

The same factor has at least **5,228** edges on every cut with smaller shore at least 301. The envelope attains that lower bound at s=1130, and its expansion ratio is smallest at s=1625. Compare the [independent common-cut margin](moore57-factor-common-cut-spectral-margin.md). This is an envelope, not a claim that any cut actually has as few as 5,228 edges.

```js
const N=3250,profile=[];
for(let s=1;s<=1625;s++){
  let L=Math.ceil(50*s*(N-s)/N);
  if((L-s)%2!==0)L++;
  let cut=Math.max(L-28*s,Math.ceil((L-26400)/2));
  if((cut-s)%2!==0)cut++;
  profile.push({s,cut});
}
if(profile.some(x=>1625*x.cut<7113*x.s)) throw Error("expansion");
if(profile[1624].cut!==7113) throw Error("bisection");
const min=profile.slice(300).reduce((a,b)=>a.cut<b.cut?a:b);
if(min.s!==1130||min.cut!==5228) throw Error("intermediate margin");
console.log(min,profile.at(-1));
```
