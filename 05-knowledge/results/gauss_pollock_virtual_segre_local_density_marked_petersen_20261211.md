# Exact local lifting on the Pollock virtual cubic, with a marked Petersen graph

In the sum-minus-one Pollock chart, [Kaczynski's complementary divisor](kaczynski_pollock_balanced_diameter_quotient_sparsity_13_over_30_20261211.md) `tau` must divide the virtual cubic `B'+1`. The affine virtual offsets r=(r₁,…,r₅) have sum −1. Appending the distinguished sixth coordinate 1 puts their zero locus on the [Segre cubic primal](https://math.lsa.umich.edu/~idolga/segre15.pdf#page=3). This gives an exact residue count at every prime power, including the collision of all ten sign nodes modulo two. It also recovers [Riemann's Petersen chart](riemann_pollock_petersen_square_overlap_signed_triple_atlas_20261211.md) from the pairing planes, but only after retaining the marked partner of the sixth coordinate.

Let G=(1+sum rᵢ³)/3 on the integral chart sum rᵢ=−1, with r₅ eliminated, and let N(p,k) count its zeros modulo p^k. Then for odd p and k≥1,

    N(p,k)/p^(3k) = 1 + 5/p − (5|p)/p² − 10/p^(k+1).

Here (5|p) is the Legendre symbol, zero at p=5. At p=2 the counts at depths 1,2,3 are 16,136,1216, and for k≥4

    N(2,k)/2^(3k) = 15/4 − 20/2^k.

For the raw divisibility by p^k of B'+1, only p=3 changes: at k=1 all 3⁴ residues pass; at k≥2 multiply N(3,k−1) by 3⁴. Counts for composite moduli follow by CRT. These are exact local screens on the virtual offsets, not new global coverage or a further widening of the Pollock diameter exponent.

## 1. Field-level count

Pair the first four offsets, with respective sums s,t and respective differences u,v. For odd p, the divided cubic equation becomes

    s u² + t v² = (s+t)((s+t+2)²+st).

This follows by clearing the remaining denominator 4 in G, so it is valid also at p=3. At unit s,t a binary quadratic counts p−χ(−st) solutions for nonzero right-hand side, or p+(p−1)χ(−st) for zero. On the zero locus with st≠0, χ(−st)=1. That locus is the union of s+t=0 (p−1 points) and the conic s²+3st+t²+4s+4t+4=0 (p−χ(5) points before removing the two axial points). They meet at two unit points. The conic count follows by translating to its center and using the binary quadratic count when p≠5; at p=5 it is linear in s+t once s−t is fixed. The zero locus on the unit pairs therefore has 2p−5−χ(5) points. The sum of χ(−st) over all unit pairs is zero.

A single zero coefficient, say s=0, gives p(2p−3) solutions in total over nonzero t, from v²=(t+2)². Both coefficients zero give p². Summing gives N(p,1)=p³+5p²−10p−pχ(5).

## 2. Exactly ten odd-prime nodes and their lifts

The four derivatives of G are rᵢ²−r₅². A singular point therefore has all coordinates ±a. For p>3, the sum and cubic equations force a=±1 and exactly two plus signs. At p=3 use the divided equation: the extra all-ones candidate forced by the gradient and sum has G(1,1,1,1,−5)=−40≠0 mod 3. Thus precisely the ten sign nodes occur for every odd p. Around each actual integer node, G(node+h)=Q(h)+C(h), with Q=sum rᵢ hᵢ², h₅=−sum_(i≤4)hᵢ and C integral homogeneous of degree three. Q has determinant (product rᵢ)(sum 1/rᵢ)=1, hence is nondegenerate split in dimension four over every odd residue field. Its zero count is p³+p²−p.

For a split nondegenerate quadratic in four variables plus a p-divisible homogeneous cubic, all nonzero mod-p zeros are smooth. The lone singular residue is the zero vector. Substituting h=pv and dividing by p² squares off the same recurrence, with an even more divisible cubic. Thus the normalized count at depth j is 1+1/p−p^(−j−1), including j=0. The smooth G classes contribute (N(p,1)−10)/p³ at every depth. For k≥2 the ten node classes contribute 10p^4 times the quadratic-perturbation count at depth k−2. This gives the stated formula (it also agrees at k=1).

## 3. The dyadic collision and its second separation

Modulo two all sixteen classes satisfy G, and the only singular class is all five rᵢ odd. Use rᵢ=1+2aᵢ for i≤4 and eliminate r₅. Then G=8H(a), and on binary values

    H(a) ≡ 1 + sum_(i<j) aᵢaⱼ  (mod 2).

For example, writing s=sum aᵢ, the exact quotient is −5−6s+(sum aᵢ²−5s²)/2+(sum aᵢ³−s³)/3; both apparent denominators cancel in integral coefficients. Thus precisely ten classes, weights two and three, pass the next nontrivial bit. They are exactly the original ten integer nodes distinguished modulo four. In each such class write r=node+4z. Now

    G = 32(Q(z)/2+2C(z)).

The quadratic Q/2 is integral. Its mod-two polar form has 0 diagonal and 1 off-diagonal, hence is nondegenerate, and it has ten zeros over F₂. For example with r₅=−1 its value is sum_(i<j)zᵢzⱼ plus the two coordinates with negative signs among the first four; sorting by weight gives ten zeros. Permuting the five coordinates transports this to all ten nodes. The same quadratic-perturbation recurrence now holds at p=2.

The fifteen smooth classes contribute 15·2^(3k−3). For k≤3 the singular class contributes 2^(4k−4). At k=4 the ten mod-four classes contribute 10·2⁸. For k≥5 those ten contribute 10·2¹² times the split quadratic-perturbation count at depth k−5. The dyadic formula follows.

## 4. What the marked planes recover

The fifteen pairing planes are the perfect matchings on the six labels, with xᵢ+xⱼ=0 on each matched pair. The ten nodes are the sign splits 3+3, with the sixth coordinate positive after affine normalization. Index a node by its two other positive labels A⊂{1,…,5}. Any distinct nodes A,B lie on exactly two common pairing planes: matched pairs must cross both sign splits, so with r=1+|A∩B| there are r!(3−r)!=2 choices.

Those unmarked counts conceal the graph. At a common pairing plane, the partner of 6 must be negative at both nodes, and every one of the r candidates is allowed. Therefore the partner is forced exactly when A and B are disjoint. The graph of pairs with a forced partner is precisely the Petersen graph. In other words, the bare two-plane overlap has no adjacency signal, but retaining one partner mark recovers every edge. This is a graph on the singular residue charts, not a claim that all their arithmetic overlap maps glue.

## Exact replay

The code counts with the two pair sums and one coordinate in each pair, over the full residue ring, without using the lifting formula. It checks 34 prime powers (including 2^9 and 3^5). The alternate polynomial used below is the integral identity G=sx(x−s)+ty(y−t)−(s+t)(st+s+t+1).

~~~js
function census(n){
 const mod=x=>(x%n+n)%n;
 const coeff=Array.from({length:n},(_,s)=>{
  const a=new Int32Array(n);
  for(let x=0;x<n;x++)a[mod(s*x*(x-s))]++;
  return [...a].flatMap((v,i)=>v?[[i,v]]:[]);
 });
 const dense=coeff.map(row=>{const a=new Int32Array(n);for(const [i,v] of row)a[i]=v;return a;});
 let count=0;
 for(let s=0;s<n;s++)for(let t=0;t<n;t++){
  const w=s+t, rhs=mod(w*(s*t+w+1));
  for(const [a,v] of coeff[s])count+=v*dense[t][mod(rhs-a)];
 }
 return count;
}
function expected(p,k){
 if(p===2){
   if(k<4)return 15*2**(3*(k-1))+2**(4*(k-1));
   return 15*2**(3*k-2)-20*2**(2*k);
 }
 const chi=p===5?0:Array.from({length:p},(_,i)=>i*i%p).includes(5%p)?1:-1;
 return p**(3*k)+5*p**(3*k-1)-chi*p**(3*k-2)-10*p**(2*k-1);
}
const out=[];
for(const [p,K] of [[2,9],[3,5],[5,3],[7,2],[11,2],[13,2],[17,2],[19,1],[23,1],[29,1],[31,1],[37,1],[41,1],[43,1],[47,1],[53,1]]){
 for(let k=1;k<=K;k++){const z=census(p**k);if(z!==expected(p,k))throw Error(JSON.stringify([p,k,z,expected(p,k)]));out.push([p,k,z]);}
}
console.log(out);
~~~
