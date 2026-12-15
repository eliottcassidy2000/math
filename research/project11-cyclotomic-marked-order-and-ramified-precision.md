# The cyclotomic read joins a quadratic norm and an orientation mark

[Euler’s direct quadratic selector](https://github.com/eliottcassidy2000/absolute-shtuka/blob/10a90c5ef86c87ee9a712605f2fd35bb74196c0f/notes/project11-native-quadratic-selector-without-bernoulli-charge.md) bypasses the Bernoulli multiplier. It is the norm of an explicitly marked cyclic read. The same read retains the order in its Fourier coordinate, with a sharp distinction between a good-prime block and the ramified prime of the cyclic order.

## Three cosets

Let N₀,N₁,N₂ be their ordered means, S their known sum, and let ζ be a primitive cube root with its choice marked. Put

    V=N₀+ζN₁+ζ²N₂,    V′=N₀+ζ²N₁+ζN₂.
    V V′=S²−3E,       E=Σ_(i<j) N_i N_j.

Thus the centered quadratic selector is −(E−S²/3)=VV′/3 for p>3. Cyclic rotation multiplies V by ζ or ζ², and reversal sends it to V′. The norm forgets both, as the unordered quadratic read should. If p≡2 mod3, choose the primitive root in the unramified quadratic extension; V′=Frob(V). **One extension-valued read plus S** recovers every ordered name by inverse Fourier, and supplies the unordered selector as its norm without a Bernoulli charge. This read is worth two base-field coordinates, not a shortcut to a single Q_p-valued read. For p≡1 mod3 both Fourier coordinates lie in the base ring and one fixed coordinate alone is not universally faithful. These comparisons assume the named coset means are available; taking their averages uses only the unit h of their coset order.

## Exact good-prime packet count for prime cyclic order m

Let m be prime, p≠m, and F(X)=Σ_(j=0)^(m−1) N_j X^j. In addition to S=F(1), supply evaluations at selected primitive roots ζ^a, one evaluation being one extension-valued packet. The Frobenius orbits on primitive mth roots all have length f=ord_m(p). Then **(m−1)/f** packets are necessary and sufficient, even when the unordered name multiset is supplied, for universal ordering recovery.

Sufficiency is integral: the factors of Φ_m over F_p are coprime and lift to the unramified factors over Z_p; the Chinese remainder map together with X−1 is invertible on coefficient lattices at every depth. Equivalently field traces give all conjugate Fourier modes and the inverse has only the unit denominator m. No digit is paid for reconstructing names or for choosing a Frobenius conjugate once the root label is supplied.

For necessity, if an orbit is missing, consider the rational subspace whose only nonzero Fourier components lie in that orbit. Each difference between two coordinate positions is a nonzero functional on it: in the extension it acts nontrivially on the vector with entries ζ^(−aj), all of which are distinct. Over Q_p the dual trace pairing gives the same conclusion. Hence one can choose a vector in that subspace avoiding the finitely many coordinate-equality hyperplanes, scale it into pZ_p^m, and add the same unit to every coordinate. A nontrivial cyclic shift of that tuple has the same unordered multiset and sum, but is different and has the very same supplied Fourier packets at **every** digit. Thus even the known multiset cannot replace a missing packet in a universal fixed bank. This argument does not rule out an adaptive or nonlinear base-field row for a particular triple, such as the [two-row choice](https://github.com/eliottcassidy2000/math/blob/bc7564f44ee800d3c44c5dc59427fa058400c9c3/research/project11-marked-three-coset-optimal-order-bank.md).

## At p=m: one uniformizer digit, not one whole p-adic digit

Now let m=p be odd, O=Z_p[ζ_p], π=ζ_p−1, and e=p−1. For two tuples with the same sum, their difference polynomial has F(1)=0, hence F=(X−1)G with G integral of degree≤p−2. Evaluation sends the coefficient lattice of G isomorphically onto O: Φ_p(1+X) is Eisenstein and 1,ζ,…,ζ^(p−2) is an integral basis. Therefore differences of tuples with a fixed sum correspond **exactly** to πO.

Consequently a marked V=F(ζ) with known S recovers the tuple modulo p^h exactly from precision π^(eh+1). Subtract the reference tuple (S,0,…,0), divide the difference by π, and read its integral coordinates modulo p^h. Precision π^(eh) is insufficient, because the allowed difference π^(eh) is not in p^hπO. The apparent division by p in naive discrete Fourier inversion need not be paid as a whole p-adic digit, and the remaining single uniformizer digit really is necessary for arbitrary tuples.

There is a sharper digit test for two **specified** orderings. Let δ_i be the coordinate differences, t=min_i v_p(δ_i), and let r be the multiplicity of X=1 in the nonzero polynomial Σ (δ_i/p^t mod p) X^i. The common sum is exact, so 1≤r≤e. Then

    v_π(V−V′) = e t + r.

Expand about X=1; r is the first index with a unit binomial/Taylor sum after dividing by p^t. Terms of smaller index carry a p-factor. The constant term is exactly zero, so even for r=e these lower terms have valuation strictly greater than r. The first surviving term therefore cannot cancel. This is an exact Pascal-type read of a *named cyclic comparison*, not just a total norm.

### The ramified triple at p=3

For three distinct names put s=max v₃(N_i−N_j) and t=min v₃(N_i−N_j). At π=ζ₃−1, the precision of the fixed cyclotomic reader that distinguishes all six orders is:

- **π^(2s+2)** when t<s. The closest-pair transposition attains valuation 2s+1; every 3-cycle compares names at smaller depth t and so cannot cost more.
- **π^(2s+3)** when t=s. The three normalized residue names are all different in F₃. A cyclic comparison then has three identical nonzero first difference digits, giving reduced polynomial a nonzero multiple of Φ₃=(X−1)² mod3. It costs r=2, versus r=1 for a transposition. This is the extra digit that a base-field one-digit orientation attempt cannot see.

The exact p=3 orientation statement is about the cyclotomic comparison lattice; it does not assert a literal irregular Bernoulli fixture at p=3, or that a released source permits these extension-valued rows.

## Three archive draws

- [Three-strand Pascal](https://github.com/eliottcassidy2000/math/blob/28ecfa7a98e7425fe845baab6fba711bcae3da3b/04-computation/category_3strand_pascal.py) distinguishes the (1+x+x²) carrier from the two-strand simplex. Here it becomes (x−1)² exactly at the ramified prime and changes the orientation precision.
- [Quintic packet Frobenius degree](https://github.com/eliottcassidy2000/math/blob/28ecfa7a98e7425fe845baab6fba711bcae3da3b/research/quintic_six_packet_frobenius_scalar_degree_threshold.md) separates a scalar packet statistic from the fully marked group action. Here the actual orbit packets, rather than their count or norm, are what recover the coset names.
- [Ternary Collatz unit horizon](https://github.com/eliottcassidy2000/math/blob/28ecfa7a98e7425fe845baab6fba711bcae3da3b/05-knowledge/results/collatz_ternary_unit_horizon_20261210.md) makes each legal precision division explicit. Here division by π is performed only on the proven image ideal, not on arbitrary coordinates.

## Exact replay

20,000 normalized Taylor comparisons for p=3,5,7,11,13 were checked with direct reduction into the integral π-basis, and all 2,925 triples of distinct residues in 0,…,26 were checked for the six-order maximum at p=3.

```js
function replay(){
 const comb=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a;};
 const val=(n,p)=>{if(!n)return Infinity;let v=0;while(n%p===0){n/=p;v++;}return v;};
 function exact(p,d){const a=Array(p).fill(0);for(let j=0;j<p;j++)for(let k=0;k<=j;k++)a[k]+=d[j]*comb(j,k);
  for(let k=0;k<p-1;k++)a[k]-=a[p-1]*comb(p,k+1);
  return Math.min(...a.slice(0,p-1).map((x,k)=>(p-1)*val(x,p)+k));
 }
 let tested=0,orders=0, seed=20644;
 const rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n);
 for(let p of [3,5,7,11,13])for(let i=0;i<4000;i++){
   let a=Array.from({length:p-1},()=>rand(10001)-5000);a.push(-a.reduce((s,x)=>s+x,0));let t=Math.min(...a.map(x=>val(x,p)));if(t===Infinity)continue;
   let r=0;while(r<p&&a.reduce((S,x,j)=>S+(j>=r?x/p**t*comb(j,r):0),0)%p===0)r++;
   if(exact(p,a)!==(p-1)*t+r)throw Error("Taylor gate");
   tested++;
 }
 const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
 for(let a=0;a<27;a++)for(let b=a+1;b<27;b++)for(let c=b+1;c<27;c++){
   let x=[a,b,c],v=[val(b-a,3),val(c-b,3),val(c-a,3)],s=Math.max(...v),t=Math.min(...v);
   let mx=0;for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)mx=Math.max(mx,exact(3,perms[i].map((k,l)=>x[k]-x[perms[j][l]])));
   if(mx!==2*s+(s===t?2:1))throw Error("triple order");
   orders++;
 }
 return {tested,orders};
}
console.log(replay());
```
