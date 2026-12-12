# Signed simplex shadows force linear monomial losses in every dimension

**Proved, December 12, 2026.** Take a binary long mark of cutoff D, s short marks of common dyadic cutoff P≥4 dividing D, and r square-zero marks. Put h=P/2−1. For every split i+j=h, the monomial target cutoff B obeys

    B/D ≥ r Q_s(i,j),
    Q_s(i,j) = Σ_(a+b≤s) C(s,a) C(s−a,b) C(i,a) C(j,b).

The bound holds uniformly even when the short tags vary with r. In particular, for every s≥2 and P≥8 the coefficient of r is strictly greater than the boundary-dimension coefficient H=C(s+h,s). This extends [Lagrange's triangular argument](https://github.com/eliottcassidy2000/math/commit/923c3a60dab3307a7a819578f0078d54d84656c3) and [Parmenides's all-cutoff two-mark theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797086994440129) to unrestricted s, and pinpoints what is special about [Ramanujan's cutoff-four tiling](https://github.com/eliottcassidy2000/math/commit/ab3866b201f96577472591a7cf79235585944b18). For three cutoff-eight marks, the monomial bounds are **28r ≤ B/D ≤ 30r+O(1)**, and the exact lattice index is 30. These are finite local tests, not an assertion about an absolute shtuka.

## The shadow replaces every translate without moving the common tail

In formal coordinates let T_h consist of the nonnegative integer vectors of coordinate sum at most h. The top weight (D−1)/D supplies r translated copies of its projected image, one per square-zero mark, since the long exponent fills precisely the unused integral weight. Every monomial mark's exponent is at least B divided by its cutoff. Therefore all these top addresses lie in the last floor(B/D) positions. Distinct addresses cannot collide.

Replace T_h by the signed shadow

    S_(i,j) = {x in Z^s : sum x_+ ≤ i and sum x_- ≤ j}.

Here x_- records positive magnitudes of the negative coordinates. Each difference of shadow points has positive and negative sums at most i+j=h. Consequently S_(i,j)−S_(i,j) is contained in T_h−T_h. This ensures two things after integer tag projection: the shadow itself is injective (any collapsed difference would collapse two different T_h addresses), and the same r translated shadows stay disjoint. Their projected diameter is no larger than the projected diameter of T_h. Translate the shadow once to align its minimum with T_h's minimum; all r copies then fit in the **original common physical tail**. Thus no bound on tag magnitude or sign is needed. Counting the disjoint supports of positive and negative coordinates and their compositions gives Q_s(i,j).

Already the split (h−1,1) gives

    Q_s(h−1,1) / H
      = 1 + s(s−1)(h−1)/((s+h)(s+h−1)).

For fixed h and large s the balanced split gives an asymptotic factor C(h,floor(h/2)) over H, since the top term uses i+j distinct sites. With s fixed and h tending to infinity, the balanced split gives the factor C(2s,s)/2^s: the degree-s terms in the count sum to this factor by Vandermonde. Neither asymptotic asserts that all shadow bounds are attainable.

The sharp contrast at small parameters is structural. For h=1 a short-address tile can consist of zero and s tags covering all residues modulo s+1. Lift the tags to preserve the full-height injectivity and place all translates beyond the fixed full-height set: the dimension slope has bounded overhead, as in Ramanujan. For s=1 the half-height set itself is an interval with tag one, so consecutive disjoint translates likewise give the exact dimension slope at any P. For all s≥2, h≥2 the bound above excludes bounded overhead relative to the dimension slope for monomial substitutions (regardless of whether it is known that an optimal nonlinear jet exists).

## General lattice upper bound, and the exact cubic lattice

Let q be a prime power at least s+1. For h≥2 choose a primitive element θ of the degree-h extension of F_q. Its h-sums of logarithms of θ+a, with a in F_q, are all distinct as multisets: a coincidence gives two monic degree-h polynomials with the same value at θ, and their difference has degree less than h. Subtract one logarithm from all tags and retain its zero as the padding symbol. This gives an injection of T_h into the cyclic group of order q^h−1. Lift these residues to nonnegative integer tags with collision-free full-height sums through degree P−1: add high base-P digits, with a multiplier greater than the largest sum of the chosen residues. Offsets in one arithmetic progression of step q^h−1, starting beyond the pure core, then pack the translates without collision. A long exponent v exceeding all these tag sums makes the distinct weight layers disjoint and gives B=Dv, hence

    B/D ≤ (q^h−1)r + O_(s,P,q)(1).

In the particular case s=3, h=3, the signed shadow has 28 sites. A full-rank lattice packing of T_3 in Z^3 therefore needs index at least 28: distinct shadow sites remain distinct in the lattice quotient. Neither abelian group of order 28, nor the cyclic group of order 29, embeds the 20 sums of length at most three in three tags and zero. A finite complete certificate enumerates the distinct nonzero tag triples (order is immaterial). Index 30 does work, with residues 1,5,19. For the physical monomial packing take integer representatives 31,65,19: their 120 words of degree ≤7 are distinct, and starts 456+30j place the square-zero copies beyond their maximum. For r≥1 the upper bound is explicitly B≤D(30r+622). The lattice optimum need not be the optimum for arbitrary nonlattice or varying-tag constructions; the latter is presently between the two slopes stated above. The nonlinear boundary dimension here is D(120+20r), attained by the corresponding known nested jets.

## Replay

The code checks all 12,780 candidate quotient tag triples (including the successful index), all 784 shadow differences in the cubic example, and the 257 explicit physical tag packs.

```js
function tuples(s,h,cb){
 const a=Array(s).fill(0);function go(x,l){if(x===s){cb([...a]);return;}for(let j=0;j<=l;j++){a[x]=j;go(x+1,l-j);}}go(0,h);
}
function triGroup(m,k,s=3,h=3){
 const M=m*k, words=[];tuples(s,h,q=>words.push(q));
 const groups=[];let trials=0;
 function go(a,start){
   if(a.length===s){
    trials++;const addresses=words.map(q=>{let x=0,y=0;q.forEach((l,i)=>{x+=l*(a[i]%m);y+=l*Math.floor(a[i]/m);});return x%m+m*(y%k);});
    if(new Set(addresses).size===words.length)groups.push(a);
    return;
   }
   for(let j=start;j<M;j++)go([...a,j],j+1);
 }
 go([],1);return {m,k,trials,count:groups.length,first:groups[0]};
}
const P=[[28,1],[14,2],[29,1],[30,1]].map(([m,k])=>triGroup(m,k));
if(P.slice(0,3).some(x=>x.count)||!P.at(-1).count)throw Error("index");
const H=[],S=[];
tuples(3,3,x=>H.push(x));
for(let x=-1;x<=2;x++)for(let y=-1;y<=2;y++)for(let z=-1;z<=2;z++){
 const a=[x,y,z];if(a.reduce((s,t)=>s+Math.max(0,t),0)<=2&&a.reduce((s,t)=>s+Math.max(0,-t),0)<=1)S.push(a);
}
const diff=(x,y)=>String(x.map((v,i)=>v-y[i])), D=new Set(H.flatMap(x=>H.map(y=>diff(x,y))));
if(S.length!==28||S.some(x=>S.some(y=>!D.has(diff(x,y)))))throw Error("shadow");
const tags=[31,65,19],pure=[];tuples(3,7,x=>pure.push(x.reduce((s,z,i)=>s+z*tags[i],0)));
const top=H.map(x=>x.reduce((s,z,i)=>s+z*tags[i],0)), offset=Math.max(...pure)+1;
for(let r=0;r<=256;r++){
 const bag=pure.concat(Array.from({length:r},(_,j)=>top.map(x=>x+offset+30*j)).flat());
 if(new Set(bag).size!==120+20*r)throw Error("tag pack");
}
console.log({P,shadow:S.length,shadowPairs:S.length**2,packs:257});
```
