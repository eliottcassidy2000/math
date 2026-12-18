# Multi-label masked gauges need exponential extension degree

[Euler's sharp single-unpinned-label bound](https://github.com/eliottcassidy2000/math/blob/5b5bc1aa120d2456189cd4155aa6752815cd7619/research/masked-additive-gauge-single-radical-sharp-size.md) prices a forced root using one cycle. When several labels can carry radicals, elementary binary alphabets behave very differently: the necessary extension degree is **exponential in the alphabet size**, hence doubly exponential in the binary dimension. This holds with only O(N) observed entries, all equal to 1 or 2.

For alphabet size N=2^d≥8 put r=floor((N+26)/32). There is a feasible masked gauge forcing the positive value
```
k_(s_r) = 2^(1/(2·3^(r−1))).
```
Every containing number field therefore has degree at least 2·3^(r−1), by Eisenstein. Conversely every positive-real feasible rational masked instance on N binary symbols admits an algebraic gauge over a field of degree at most 3^N. Thus the scale exp(Θ(N)) is sharp, not the constant in its exponent.

## Short circuits multiply the radical depth

Split the alphabet into two halves by its first bit. Choose r distinct special increments s_1,…,s_r that cross the halves; every other used increment keeps its first bit zero. Plan one circuit with two positively traversed s_1 edges, followed by r−1 circuits with two positively traversed s_i edges and six *negatively* traversed s_(i+1) edges. In characteristic two a backwards traversal has the same displacement but the opposite exponent in the cycle equation.

There are K=2+8(r−1)=8r−6 special edge occurrences. For each occurrence choose an unused vertex in the zero half whose translate by that increment is unused in the one half. At occurrence j there are at most 2(j−1) forbidden choices in the zero half, so this works if N/2≥2K−1, which is exactly guaranteed by the displayed r. In each circuit alternate the traversal parity of the special edges, and join each endpoint to the next starting vertex via a same-half base edge. All chosen vertices are distinct, each circuit closes because its special edge count is even, and distinct circuits have disjoint vertex sets. Include the physical reverse of each base edge. For a negatively traversed special edge observe only its reversed orientation, so there is no two-edge loop pinning that special label.

Set every observed entry and diagonal to 1 except for one positively traversed s_1 edge on the first circuit, of weight 2. The base two-cycles pin their increment weights to 1. The long circuits now give exactly
```
k_(s_1)^2 = 2,
k_(s_i)^2 = k_(s_(i+1))^6   (1≤i<r).
```
These equations have the stated positive solution. The cycles used generate the cycle space of the mask: deleting one physical edge per reverse pair and one edge from each remaining long cycle leaves a forest. Consequently the solution extends to consistent vertex potentials by the [masked forest criterion](partial-additive-gauges-smith-cycles-force-arbitrary-odd-radicals.md). The odd Smith torsion is cyclic of order 3^(r−1), since localizing away from 2 first eliminates all base labels and then the displayed chain reduces to 3^(r−1) times the last generator. This does not claim that its entire 2-primary part splits.

## An upper bound for arbitrary masks

With observed positive diagonals, use the normalized variables U(x) on vertices and k_d on nonzero increment labels. Each observed off-diagonal comparison then has row e_x−e_z+e_d in the integer exponent matrix. There are at most N+(N−1) columns and every row has Euclidean norm at most sqrt(3). Let its nonzero Smith factors be n_1,…,n_b. Their product is the gcd of its nonzero rank-b minors and is at most 3^(b/2) < 3^N by Hadamard. Integer monomial changes of variables and equations reduce the real system to y_j^(n_j)=a_j with rational a_j>0 and harmless free variables; consistency of the zero rows is part of positive-real feasibility. Set free variables to 1 and adjoin the positive roots. Their compositum has degree at most product n_j. This supplies the claimed upper bound without any assumption on the lengths of physical cycles.

The sharp contrast is between a root index read from one simple circuit and a sequence of short compatible circuit equations that **multiplies** indices. A full translation-invariant bond is a different object: its additional orbit equations forbid this construction. This is a local comparison result about masked data, not a prime-gap estimate or absolute arithmetic descent.

## Integer replay

Construct the disjoint cycles and check every physical edge by using exact logarithmic exponents with common denominator 2·3^(r−1), for alphabets up to 1024.
```js
function chain(d,r){
 const N=1<<d,H=N/2,K=8*r-6;if(H<2*K-1)throw Error("insufficient space");
 const seen=new Set, edges=new Map, pot=new Map, den=2n*3n**BigInt(r-1);
 const logK=d=>d>=H?3n**BigInt(r-1-(d-H)):0n;
 const add=(x,y,b)=>{const key=x+":"+y;if(edges.has(key)&&edges.get(key)!==b)throw Error("conflict");edges.set(key,b);};
 for(let q=0;q<r;q++){
  const seq=q===0?[[0,1],[0,1]]:[[q-1,1],[q-1,1],...Array.from({length:6},()=>[q,-1])];
  const pairs=seq.map(([id,sign],j)=>{
   const s=H+id;let x=0;while(seen.has(x)||seen.has(x^s))x++;
   if(x>=H)throw Error("matching");const y=x^s;seen.add(x);seen.add(y);
   return j%2?[y,x,sign]:[x,y,sign];
  });
  pot.set(pairs[0][0],0n);
  for(let j=0;j<pairs.length;j++){
   const [x,y,sg]=pairs[j],z=pairs[(j+1)%pairs.length][0],b=q===0&&j===0?1:0;
   if(sg===1)add(x,y,b);else add(y,x,b);
   if((y^z)>=H||y===z)throw Error("base");
   add(y,z,0);add(z,y,0);
   const v=pot.get(x)+BigInt(sg)*(logK(x^y)-BigInt(b)*den);
   pot.set(y,v);
   if(pot.has(z)&&pot.get(z)!==v)throw Error("cycle");
   pot.set(z,v);
  }
 }
 for(const [key,b] of edges){const [x,y]=key.split(":").map(Number);
  if(logK(x^y)+pot.get(x)-pot.get(y)!==BigInt(b)*den)throw Error("weight");
 }
 return [den,seen.size,edges.size];
}
for(let d=3;d<=10;d++){
 const N=1<<d,r=Math.floor((N+26)/32),[m,n,e]=chain(d,r);
 if(m!==2n*3n**BigInt(r-1)||n!==16*r-12||e!==24*r-18)throw Error([d,r]);
}
```
