# Delayed index-two towers: a bounded cost for negation symmetry at every delay

The [sign-quotient band theorem](https://github.com/eliottcassidy2000/math/blob/57322879416e0ce7da5972c38ff4311b0edd9bf9/research/ramanujan_schur_sign_quotient_finite_band_and_3511_count_20261214.md) removes all edges spanning at least s levels, for doubling delay s. At s=1 and index two this forbids every symmetric triple. At s=2 the exact symmetric optimum follows from adjacent-level absorbers. For **every s>=2**, the sharp band still carries enough to leave only a bounded number of sign vertices, regardless of tower height.

Assume p is an odd prime with odd doubling order (p−1)/2, and s=v_p(2^((p−1)/2)−1)>=2. Write m_k=p^min(k−1,s−1) for the number of sign vertices at level k, and W=sum_{k=1}^t m_k. There is a packing in the sign quotient leaving at most 2 min(t,s−1) vertices, except when p=2 mod 3 and s is odd, when the bound is 4 min(t,s−1). A sign-quotient triple lifts to a pair of orbit triples. Thus the fraction that can be packed symmetrically tends to one down any such fixed tower. The lost number of orbit triples relative to the unrestricted counting upper bound is at most floor(4(s−1)/3) in the first case and floor(8(s−1)/3) in the second. The conclusion is conditional on the displayed delay and index existing at the given prime; no assertion about how often a larger delay occurs.

## Exact restricted optimum: allow same-level triples and only the maximum cross-gap

The unrestricted signed optimum at every delay was independently obtained by [Hadamard's adjacent-tag construction](https://github.com/eliottcassidy2000/abstract-structures/commit/1f94d7f944b84604cb02783316282ef68fac1b26). The rectangle instead answers a different question: **with shorter cross-gaps forbidden**, the precise optimum is
```
2 sum_(j=1)^(min(s−1,t)) floor( (sum_(k<=t, k=j mod (s−1)) m_k)/3 ),
```
where the inner sum is over positive levels k=j,j+(s−1),…. The upper bound is immediate since no allowed edge connects distinct chains. The schedule above matches this upper bound in the two small corner cases. Here is the repair that makes it exact also in the 2-by-2 case.

Since Q and p are both 2 mod 3, instead leave a 5-by-5 corner. Tile all but the last five rows vertically, followed by all but the final five columns horizontally. In coordinates (i,j) counted from zero within the final 5-by-5 corner, the following eight bars leave exactly (2,2):
```
rows 0,1: columns 0..2 in each;
columns 3,4: rows 0..2 in each;
columns 0,1: rows 2..4 in each;
rows 3,4: columns 2..4 in each.
```
Both extents are at least 23 in this branch. If more reserves are needed, untile one vertical triple in the center column above this corner. All four reserves are then in one column; the gap-s−1 absorber pairs them arbitrarily. As c=p^(s−1)=1 mod 3 in this branch, the unmodified modulo-three schedule uses either one or four reserves, so top leftovers are exactly the chain weight mod 3.

For example, when p=1 mod 3 all m_k=1 mod 3. If t=(s−1)(3n+2), every chain ends with two unused sign vertices, exactly 2(s−1) in all. That loss is intrinsic to forbidding shorter gaps, even though adjacent absorbers can reach the full global counting bound. The 5-by-5 corner separates the geometry of residue rails from the arithmetic of their final remainders.

## A rectangle of phase digits

At level k the sign quotient is represented by 1+pu with u modulo p^min(k−1,s−1). Indeed, signed powers of 2 supply exactly one element above each nonzero mod-p residue in the stable modulus p^s, and reduction transports the sign class. At any one level, an arithmetic progression of three phases gives a Schur triple: the two endpoints sum to twice the middle. For a stable level put Q=p^(s−2) and write u=a+Qb on a Q-column by p-row rectangle. Horizontal and vertical consecutive triples both work.

Two different phases u,v in the same column can absorb **any** target exactly s−1 levels lower. Write u−v=Qw with w nonzero mod p. Choose a signed representative C of the lower target with C=w mod p, possible by index two. In the upper modulus take A=1+pu and B=p^(s−1)C−A. Modulo p^s, −B=1+pv, so its upper sign label is exactly v. This realizes the absorption at the maximum span allowed by the finite band. The lower level need not already be stable.

## Rail schedule, including the 2-by-2 corner

Set q0=Q mod 3 and p0=p mod 3. Tile all but the last p0 rows vertically and then all but the last q0 columns horizontally in those remaining rows. This leaves a q0 by p0 corner. Untiling a vertical triple in one corner column increases the number of reserves in that column by three, without affecting other columns. In the 1-by-1 or 1-by-2 corner, all reserves can therefore lie in one column. In the 2-by-2 corner, put all additional reserves in one column; the other retains two, so the maximum number of disjoint same-column pairs is still the floor of half the total reserves. The corner types listed exhaust the possibilities since Q is a power of p: p=1 mod 3 gives 1-by-1; p=2 mod 3 with s even gives 1-by-2; p=2 mod 3 with s odd gives 2-by-2.

Split levels into their residue chains modulo s−1. Each chain's first level lies below s. Sweep up a chain. If x same-column pairs at the current level owe targets to the previous one (initially x=0), choose y the least nonnegative residue of m_k−2x modulo 3. At a stable level increase y by 3 only if 2x+y is below the size of the corner. Reserve 2x+y vertices by the rectangle rule, pair 2x of them within columns, and let the remaining y vertices request pairs from the next level, or remain unmatched if this is the top. The initial unstable level has x=0 and only needs the usual one-dimensional consecutive triple packing. Feasibility of the stable rule is uniform: x is at most four; the first two corner types have x<=2 and r=2x+y at most five, and the 2-by-2 case uses at most ten. All extra reserves in the chosen column fit: the p=2 mod 3 odd-order prime here is at least 23 (test the smaller primes 5,11,17), while p>=7 in the 1-by-1 case. Within the rectangle each removed vertical interval is a whole triple. Each source pair can target its assigned lower vertex independently by the congruence above.

The final y is at most two except for the 2-by-2 corner: the only way the extra three are needed is x=0, with y initially one, giving four. Summing over the chains proves the claim. If L sign vertices are left, the resulting number of symmetric orbit triples is 2(W−L)/3, and floor(2W/3)−2(W−L)/3=floor(2L/3), giving the stated loss bounds. The s=2 construction has one chain and is exact because leaving at most two sign vertices is optimal.

The following 96 bookkeeping replays use phase-grid parameters rather than pretending p=7 or 23 has those delayed orders. Actual p=3511 residue checks at s=2 are in the preceding note.
```js
let checks=0;
for(const p of [7,23])for(let s=2;s<=4;s++)for(let t=1;t<=16;t++){
 const Q=p**(s-2),N=p*Q,q0=Q%3,p0=p%3,min=q0*p0;
 let total=0, covered=0, excess=0;
 for(let j=1;j<=Math.min(s-1,t);j++){
  let x=0;
  for(let k=j;k<=t;k+=s-1){
   const n=p**(Math.min(k,s)-1), stable=k>=s;
   let y=(n-2*x)%3;
   if(stable&&2*x+y<min)y+=3;
   const r=2*x+y;
   if(r>n||r<0||(n-r)%3)throw Error("size");
   if(stable){
    const pairs=q0*Math.floor(p0/2)+(Math.floor((p0+(r-min))/2)-Math.floor(p0/2));
    if((r-min)%3||pairs<x||r-min>p-p0)throw Error([p,s,t,j,k,x,y,pairs]);
   }
   total+=n;covered+=n-r+3*x;
   if(k+s-1>t){excess+=y;if(y>(min===4?4:2))throw Error("remainder");}
   x=y;
  }
 }
 if(total-covered!==excess||excess>(min===4?4:2)*Math.min(s-1,t))throw Error("count");
 checks++;
}
if(checks!==96)throw Error(checks);
```
