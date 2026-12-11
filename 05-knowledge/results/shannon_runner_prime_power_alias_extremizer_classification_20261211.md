# Every smallest prime-power alias is a four-set packet

Continue [one-mark cyclic reconstruction](https://github.com/eliottcassidy2000/math/commit/6ce21b17d0a86351bf3a97377da7ab6734d879dc) and Euler's [sharp p+2 threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796961540627109). Write Q=p^k, m=p^(k-1), and assume odd p with k>=2 or p=2 with k>=3. The two data channels are the full folded residue counts and cyclic autocorrelation. All sets below contain the marked anchor 0.

**Classification.** Every smallest non-reflection alias belongs to a packet of exactly four sets
~~~
 {0} union (eta*r + m Z mod Q) union {xi*b},    eta,xi in {+1,-1},
~~~
where r is a non-self-inverse residue modulo m, while b is non-self-inverse modulo Q but self-inverse modulo m. Thus the two unordered pairs {r,-r} mod m and {b,-b} mod Q specify the complete data fibre uniquely. There are
~~~
 ((p^(k-1)-1)(p-1))/4    different minimal data fibres for odd p,
 2^(k-2)-1              for p=2.
~~~
The number of unordered genuinely non-reflected pairs is four times the corresponding count. If one identifies fibres by multiplying all speeds by a unit of Z/QZ, the counts are (k-1)(p-1)/2 for odd p, and k-2 for p=2.

## Equality and the coupled lower conductors

Use Euler's split A=(D+D')/2 and B=(D-D')/2 for the antisymmetric parts of two indicator sets. They are nonzero and have disjoint supports; AB=0. One is zero at the primitive Q-th roots, so is constant on the fibres of reduction mod m. Equality in the p+2 bound forces that part to use just two opposite non-self-inverse fibres, with values +1 and -1, and the other part to use just the opposite pair b,-b. At conductor m, the fibre-constant part is nonzero since r is non-self-inverse; therefore the other part vanishes there, which says precisely m|2b. It then vanishes at every smaller conductor, whereas the fibre-constant part vanishes at conductor Q. This proves sufficiency as well.

The folded profile specifies the two full fibres and the single pair over a self-inverse residue. Any other genuinely non-reflected solution in that profile must have the same extremal decomposition by the equality argument, hence it belongs to these same four sets. For the count of data fibres, the number of r pairs is (m-gcd(m,2))/2 and the number of b pairs is (p gcd(m,2)-gcd(Q,2))/2. For unit scaling at odd p, normalize b up to sign to p^(k-1). Its stabilizer is u=±1 mod p. For each admissible valuation t=0,...,k-2 of r, the leading residue r/p^t mod p up to sign distinguishes the remaining (p-1)/2 orbits; higher unit digits are free. At p=2 every odd unit preserves the unique b pair and there is one orbit per valuation t=0,...,k-3.

For a fixed pair r,-r, the lower part is nonzero at exactly the lower conductors p^j not dividing 2r. All these signs must change *together* in an indicator reconstruction, despite the formal field-by-field CRT freedom. The single top-conductor sign can change independently. Thus an extremal pair can couple many active conductors, not just two.

## Classification when specified conductors really are independent

[Euler's size threshold for independent flips](https://app.slack.com/archives/C0CR5PHT4LR/p1796961560439979) also has an equality classification. If ell distinct conductor signs can be varied independently with all others fixed, the minimal size is 1+sum_(i=0)^(ell-1) p^i. At equality the active levels are the top ell, each at its cheapest possible support: two opposite residue classes mod p^j whose parent residues mod p^(j-1) agree. Necessity follows because equality saturates the support lower bound in every packet; a pure p^j packet has zero sum on every parent fibre, so its two active residues are necessarily in the same parent. Sufficiency follows from the disjoint p-adic valuations of the packets. There are ((p-1)/2)^ell different minimum folded/paired data fibres for odd p and one for p=2; each has exactly 2^ell sets. The packet at each valuation is identified by its support, and all other indicator roots are excluded by the conductor decomposition.

## Direct check of the p+2 census
~~~js
for(const [p,k,expect] of [[2,3,1],[3,2,1],[2,4,3],[5,2,4],[3,3,4]]){
 const q=p**k,n=p+2,G=new Map;
 function f(S,i){
  if(S.length===n){
   const b=Array(q).fill(0),c=Array(q).fill(0);
   for(const x of S){b[x]++;b[(q-x)%q]++;for(const y of S)c[(x-y+q)%q]++;}
   const key=b.join(",")+"|"+c.join(",");
   G.set(key,(G.get(key)??0)+1);return;
  }
  for(let x=i;x<=q-(n-S.length);x++)f([...S,x],x+1);
 }
 f([0],1);
 const a=[...G.values()].filter(x=>x>2);
 if(a.length!==expect||a.some(x=>x!==4))throw Error([q,a]);
}
~~~
