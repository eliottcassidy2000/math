# Exact gap spectrum of the radix-seven Ferrers height fiber

[Kaczynski's four-way radix-seven packet](kaczynski_ferrers_quaternary_septenary_homometric_fibers_20261211.md) and [Hadamard's physical construction](hadamard_ferrers_radix_seven_homometric_clone_fibers_20261211.md) give 4^k strong tournaments at one response and common order n=8·7^k−2. The addresses are not clustered at a single resolution. Here is the exact multiset of adjacent height gaps, including the smallest actual gap: **2^((47/168)n+O(1))**, without adding any padding vertices or changing the response. This quantifies tolerance to absolute errors in the height read, not coverage of consecutive odd values.

## Ordered factors and literal gap formula

Order the four degree-16 supports as
    S₀={0,4,5,10,13,15,16},   S₁={0,3,5,6,11,15,16},
    S₂={0,1,5,10,11,13,16},   S₃={0,1,3,6,11,12,16}.
Write p_i(x)=Σ_(d∈S_i) x^d, t_j=7^j and M_i(t)=2^(16t)p_i(2^(−t)). This reads the motifs from the high end; taking the same four supports with reflected order is allowed since reflection permutes the quartet. Put D=16Σ_j t_j. For a word a=(a₀,…,a_(k−1)) the binary address is z(a)=∏_j M_(a_j)(t_j). The common reciprocal polynomial and Hadamard's exact height identity give
    H(a)=constant+(3z(a)−1)/2+b₁(z(a)),     b₁(z)=((z−1)/2 mod 2).
Every address is odd. The order of z, and hence H, is ordinary lexicographic order of a.

In detail, at the first differing layer j let x=2^(−t_j). The first difference of successive factors p₀,p₁,p₂,p₃ occurs at degrees 3,1,3 respectively. Their successive pointwise differences are at least x³/2, (23/32)x, and 3x³/4 for 0<x≤1/2, by collecting the consecutive positive-negative terms. The product of the later factors is between 1 and 1/(1−x^7): its binary coefficients are disjoint by residue decoding and its support is a subset of the nonnegative multiples of 7 in the x-variable. Also p_i(x)≤2. Thus even the least tail on the larger choice versus the greatest on the smaller cannot change the order. The worst loss is ≤2x^7/(1−x^7)≤(16/127)x³. In particular if two words first differ at layer j, their z-gap is at least 2^D x³/3, since the normalized common prefix is ≥1.

Every adjacent lexicographic pair has exactly one transition i→i+1 at its first differing position j, with identical prefix (a₀,…,a_(j−1)), all 3's on the departing tail and all 0's on the arriving tail. Its exact difference in z is
    Δz = [∏_(h<j) M_(a_h)(t_h)] ·
         [M_(i+1)(t_j)∏_(h>j) M₀(t_h) − M_i(t_j)∏_(h>j) M₃(t_h)].
The height gap is 3Δz/2, except subtract one at the root transition 1→2. Indeed only the root factor affects bit 1, whose values in this motif order are 1,1,0,0, because this bit tests membership at degree 15. Each transition type i at depth j occurs 4^j times. This yields the entire gap multiset, keeping multiplicity. It exhibits two gap scales per depth, from the 3,1,3 rule, rather than assuming all four branches are equally spaced.

## Smallest gap and error margin

For a deepest-layer change the tails are empty. All prior shares of the height correction agree when k≥2. The smallest local neighbor gap is p₁−p₀: it is smaller than x³, whereas p₂−p₁≥(23/32)x, and
    (p₃−p₂)−(p₁−p₀)=(1−x)(x⁴−x¹¹)>0.
The smallest common prefix product comes from all zeros. No earlier layer competes: at its latest possible position j=k−2 the integer gap is at least 2^(D−3·7^(k−2))/3, while the best deepest-layer pair has integer gap less than 2·2^(D−3·7^(k−1)) (the prefix normalized product is at most 2, as its coefficients are binary). The scale ratio is at least 2^18/6, so the possible −1 height correction cannot change that comparison. For k=1, the three integer gaps are 5,080, 23,622, 7,112, and the correction also does not change the winner. Consequently for every k≥1 the exact minimum is
    (3/2)[M₁(7^(k−1))−M₀(7^(k−1))] · ∏_(j<k−1) M₀(7^j).
It occurs between the all-zero address and the address ending in 1 with the same prefix. Now log₂ of this minimum is D−3·7^(k−1)+O(1)=(47/168)n+O(1), as claimed. With the response fixed, nearest-height decoding can tolerate any absolute error less than half this value throughout the family. At or above half the gap uniform recovery from a real read is impossible, by the midpoint of the two closest targets.

Exact replay: all 1,359 adjacent gaps through depth five, including the location of the unique nearest pair and every layer multiplicity.

<details><summary>Node.js exact replay</summary>

```js
const assert=require("node:assert/strict");
const motifs=[[0,4,5,10,13,15,16],[0,3,5,6,11,15,16],[0,1,5,10,11,13,16],[0,1,3,6,11,12,16]];
const h=z=>(3n*z-1n)/2n+((z>>1n)&1n);
let total=0;
for(let k=1;k<=5;k++){
 const values=Array.from({length:k},(_,j)=>motifs.map(a=>a.reduce((x,d)=>x+(1n<<BigInt((16-d)*7**j)),0n)));
 let z=[1n],word=[""];
 for(const v of values){z=z.flatMap(x=>v.map(a=>x*a));word=word.flatMap(x=>["0","1","2","3"].map(a=>x+a));}
 const piece=(j,i)=>values[j][i+1]*values.slice(j+1).reduce((v,a)=>v*a[0],1n)-values[j][i]*values.slice(j+1).reduce((v,a)=>v*a[3],1n);
 const census=Array.from({length:k},()=>[0,0,0]);
 let min,at=[];
 for(let a=1;a<z.length;a++){
  const u=word[a-1],v=word[a],j=[...u].findIndex((x,d)=>x!==v[d]),i=+u[j];
  const pref=values.slice(0,j).reduce((x,c,d)=>x*c[+u[d]],1n);
  assert.equal(z[a]-z[a-1],pref*piece(j,i));
  const gap=h(z[a])-h(z[a-1]);
  assert.equal(gap,3n*pref*piece(j,i)/2n-BigInt(j===0&&i===1));
  assert.ok(gap>0n);census[j][i]++;
  if(min===undefined||gap<min){min=gap;at=[u,v];}
  total++;
 }
 for(let j=0;j<k;j++)assert.deepEqual(census[j],[4**j,4**j,4**j]);
 const target=3n*(values[k-1][1]-values[k-1][0])*values.slice(0,-1).reduce((x,a)=>x*a[0],1n)/2n;
 assert.equal(min,target);
 assert.deepEqual(at,["0".repeat(k),"0".repeat(k-1)+"1"]);
}
console.log({total});
```
</details>
