# Exactly how many p-adic balanced-cut digits escape every cyclic check?

Status: proved for a finite marked permutation lattice. The formula applies to arbitrary finite permutation groups; the sharp slot minimum below is for elementary abelian acting groups. No claim about arithmetic Frobenius.

This lifts the binary formulas of [Euclid](https://github.com/eliottcassidy2000/abstract-structures/blob/f71119fd1ab168e893458bd167542bed0620531c/abstract-concepts/balanced-cut-group-fixed-lifts-and-generator-blind-bit.md) and [Euler](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4c2bf57495d69061047fa050a1cdf3440cee4285/sources/balanced-cut-group-fixed-lift-obstruction.md) to every prime and precision. The specific distinction between fixed digits and true integral lifts also occurs in the [archived wild Fourier comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/7b14d4c0b5554980175ecf3d9ec87e19c19da597/abstract-concepts/wild-fixed-digits-versus-integral-angular-lifts.md).

## Arbitrary finite transport group

Let R=Z/p^k, assume p^k divides the number N of slots, and let
A=ker(sum: Z^N→Z), E=ker(sum: R^N→R), Q=E/R1.
For a permutation group G write m_i for its orbit sizes, g=gcd(m_i), and g_s for the gcd of the cycle lengths of a single element s∈G. Put
```
l = v_p(g),       u = max_s v_p(g_s),
a = v_p(N/g),  t = min(k,a),  L = max(0,k-l),
h = t - max(L, 0, min(a,k-(l-u))).
```
Then the quotient of classes liftable integrally under every individual s by those liftable integrally under the whole group is cyclic of order exactly p^h.

Proof. A G-fixed class has x with sx−x a constant vector, which is independent of the chosen representative. A fixed lift for s forces that constant to vanish. Thus on classes passing every cyclic check, x is constant with residue b_i on each full orbit. Put S = sum_i(m_i/g)b_i. The E condition is gS=0 in R, so S is divisible by p^L. Conversely all values in p^L R occur: some coefficient m_i/g is a unit at p. Adding a constant to x changes S by a multiple of N/g, so S is read modulo p^t. The hypothesis p^k|N ensures L≤t.

For any representative with orbit residues b_i, a truly fixed lift is obtained by changing integral orbit constants by multiples of p^k to make their weighted sum zero. After dividing the sum by g this is exactly S=0 mod p^k, since gcd(m_i/g)=1. Allowing a constant change of representative makes this condition S=0 mod p^t. For the s-chart the same argument uses S_s=(g/g_s)S and cutoff min(k,v_p(N/g_s)). Since g_s divides g, writing δ=v_p(g/g_s) gives the equivalent threshold S=0 mod p^{max(0,min(a,k−δ))}, where a=v_p(N/g). The cutoff must be computed after the orbit weight is changed, not by simply subtracting δ from t. The strictest s has δ=l−u. All passing S therefore form p^{max(L,0,min(a,k−(l−u)))}R modulo p^t, giving the claimed quotient. As a boundary example use p=2, k=3 and two regular orbits of C4×C2. Here a=1 and δ=1, but the cyclic tests detect the whole one-bit global parity obstruction: no digit is hidden.

## Sharp slot law for elementary abelian transport

For every prime p and 1≤h≤k, the smallest slot count giving h invisible digits at precision p^k with an elementary abelian p-group is
```
p^(k+h),    if h<k;
2p^(2k),    if h=k.
```

Lower bound: h≤t−L≤v_p(N)−k, so N is a positive multiple of p^(k+h). For h=k this already gives N≥p^(2k). If N were exactly p^(2k), then the requirements h=t=k and L=0 force v_p(g)=k. Also l−u≥k forces u=0, so every group element fixes a slot (each has order dividing p). An elementary abelian action is abelian, so all point stabilizers inside one orbit coincide. Each has index at least p^k, while there are at most p^k orbits. Their union misses an element: their sizes sum to at most the size of the group, but they all share the identity; if only one stabilizer occurs it is proper. This contradicts u=0. Divisibility raises the lower bound to 2p^(2k).

Construction: let q=p^h and use the additive group of F_q². Its q+1 distinct one-dimensional F_q subspaces cover the group. For each line take its transitive coset action of size q. Repeat any line until there are exactly p^k orbits if h<k, or 2p^k orbits if h=k. These numbers are at least q+1. Every group element belongs to some line and so fixes every point of that orbit; all cyclic g_s equal one, while g=q. The formula gives h exactly. The class with residue p^(k−h) on just one orbit generates the hidden quotient. At p=2,k=1 there are 8 slots; at p=2,k=2 there are 8 slots for one invisible digit and 32 for two. At p=3,k=2 the corresponding thresholds are 27 and 162. No claim of the full-depth slot minimum is made for arbitrary nonabelian groups.

Archive bridges used: [four-state Moore routing](https://github.com/eliottcassidy2000/math/commit/a210011cdb00fd56eb6d9c697f706ca38ff6f106) keeps exact integer path counts distinct from Boolean occupancy; [first-departure word counts](https://github.com/eliottcassidy2000/math/commit/ea2aee38a1ba07e896558c3722f20f81d0fc3057) retain the marked port instead of only the scalar count; [Pell–Pollock height squares](https://github.com/eliottcassidy2000/math/commit/45712c279dd3a0f203b41dac564aa422e16b944b) distinguish a residue letter from its actual lift. Here the retained datum is a normalized orbit-volume congruence; the spread is a graph-independent extremizer.

## Integer replay of the valuation law

```js
function v(p,n){let e=0;while(n%p===0){n/=p;e++;}return e}
function counts(p,k,m,gs){
 const N=m.reduce((a,b)=>a+b,0), gcd=(a,b)=>b?gcd(b,a%b):a;
 const g=m.reduce(gcd), r=p**k;
 const a=v(p,N/g), t=Math.min(k,a), L=Math.max(0,k-v(p,g));
 const passing=new Set(), predicted=p**(t-Math.max(L,0,Math.min(a,k-v(p,g)+Math.max(...gs.map(s=>v(p,s))))));
 for(let S=0;S<r;S++) {
   if(g*S%r) continue;
   if(gs.every(s=>(g/s)*S%gcd(r,N/s)===0)) passing.add(S%(p**t));
 }
 if(passing.size!==predicted) throw Error([p,k,m,gs]);
 return passing.size;
}
for(const p of [2,3,5,7])for(let k=1;k<=3;k++)for(let h=1;h<=k;h++){
  const m=Array((h===k?2:1)*p**k).fill(p**h);
  if(counts(p,k,m,[1])!==p**h) throw Error("spread test");
}
for(const p of [2,3,5])for(let k=2;k<=3;k++){
  const m=Array(p**k).fill(p**(k+1));
  if(counts(p,k,m,[1,p])!==p**k) throw Error("regular test");
}
if(counts(2,3,[8,8],[1,2,4])!==1) throw Error("small complement cutoff");
console.log("31 exact spread, regular-lift, and small-cutoff comparisons");
```
