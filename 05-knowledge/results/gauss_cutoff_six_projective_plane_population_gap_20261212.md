# Cutoff six turns the monomial jet slope into projective-plane geometry

**Proved, December 12, 2026.** For s short marks of cutoff six, one long cutoff D divisible by six, and r square-zero marks, write v=s²+s+1. The monomial population slope is exactly **v** in units of D for every prime power s, with bounded overhead. If v is prime and no projective plane of order s exists, the slope is strictly larger than v even when the integer tags vary with r. For s=6 this gives an explicit strict loss above 43; a lattice packing requires exactly **48**, which supplies an upper slope of 48 with bounded overhead. The unrestricted slope between these two bounds is not determined here.

This is the first half-height **two-sum** case in the [signed-shadow bound](https://github.com/eliottcassidy2000/math/commit/4ff17c77e972b2c034e66998193f0266dd842edb). The finite-phase pullback is the mechanism in [Fermat's simplex packing reduction](https://github.com/eliottcassidy2000/math/commit/cc2a741b7e14507a9c46ac57073bcbaa3937e8a3). The new step is a local prime-tile obstruction: it converts the absence of a projective plane into a uniform quantitative penalty that does not assume fixed tags.

## Two-sums and their projective shadow

Let A={0,e_1,...,e_s} and T=A+A in Z^s, with repeated summands allowed but unordered. The half-height address set is T. Its signed shadow S=A−A has exactly v formal sites, and S−S=T−T. Therefore a monomial solution supplies r disjoint copies of the projected S in an integer interval of length L=floor(B/D); all arguments are independent of the size, sign or common divisor of the tags. The shadow must be injective and has no larger projected diameter than T, so aligning projected minima keeps the copies in the same interval. This gives L≥vr. A lattice of index v avoids T−T precisely when the quotient images of A are a perfect difference set: every nonzero residue is their ordered difference in exactly one way.

For prime-power s=q, such a set is obtained as follows. The multiplicative quotient F_(q³)^×/F_q^× is cyclic of order v. The q+1 projective points of the trace-zero plane give the set. A nonidentity multiplier moves the plane to a distinct plane: a multiplier preserving it preserves the trace functional up to a base-field scalar, so nondegeneracy of the trace forces the multiplier to be that scalar. The two distinct planes have exactly one projective point in common. Thus each nonidentity quotient element appears once as a difference. Translate the difference set so it contains zero. Lift the other residues to nonnegative integer tags by adding separate high base-six digits with a large enough common multiplier to keep all degree≤5 sums distinct. The square-zero offsets in an arithmetic progression of step v avoid each other; start beyond the fixed pure core. The long exponent v r+O_s(1) then keeps all physical weight levels disjoint. This realizes the sharp lower slope with fixed tags.

## A finite window forces an impossible projective plane

The following localized prime-tile argument is included explicitly; compare the global prime-size tiling theorem of [Horak and Kim](https://arxiv.org/abs/1603.00051). Assume v=p is prime. Write b(z) for an indicator of packing centers on Z^s and write Q for the sum of translations by elements of S, so Qb counts coverage. Suppose coverage is exactly one on W=[−p,2p−1]^s. For x in [−1,p]^s, apply Q^(p−1) to the known coverage: all required inputs lie in W, since S has coordinates in {−1,0,1}. Modulo p this yields

    0 = Q^p b(x) = Σ_(t in S) b(x−pt) (mod p).

The middle equality is Frobenius for commuting translations. There are exactly p binary summands, so all agree. Since 0,e_i belong to S, one obtains b(x)=b(x−p e_i) for all x in the inner box. Periodically extend b restricted to [0,p−1]^s. The periodic extension still satisfies Qb=1 there: its convolution uses only the layer [−1,p]^s, whose boundary matches the corresponding opposite boundary by the identities just proved. This would give a tiling of F_p^s. The complement indicator is nonconstant, with mean 1/p, so it has a nonzero Fourier coefficient at some nontrivial character. The Fourier convolution identity forces the sum of that character over S to vanish. A vanishing sum of p p-th roots of unity with integer nonnegative multiplicities has all multiplicities equal, by the minimal polynomial 1+X+...+X^(p−1). Thus the character defines a linear projection taking S bijectively to F_p.

The images of A now form a perfect cyclic difference set. Their translates are the lines of a projective plane of order s: any two points fix a unique translating line and any two distinct translating lines meet once, both by uniqueness of the difference. Consequently if this plane does not exist, no packing can perfectly fill the one window W above.

Periodize any of the projected r-packings modulo its containing interval length L. Write π:Z^s→Z/L for the tag map. For each shift θ in Z/L pull back the center indicator by z↦π(z)+θ. Coverage on Z^s is exactly the projected coverage at that address. For a uniformly random θ the uncovered probability at *each* site is δ=1−pr/L, even if π is not onto. If δ<1/(3p)^s, a union bound gives one θ with no hole in W, a contradiction. We conclude

    B/D ≥ L ≥ pr / (1−(3p)^(−s)).

This proves a strict population penalty uniformly even as the tags grow. For s=6, p=43, there is no order-six plane by [Bruck–Ryser](https://doi.org/10.4153/CJM-1949-009-2): six is 2 mod 4 and has the square-free prime factor 3. The same argument applies, for example, at s=14 and s=21 (v=211 and 463 respectively).

## Exact lattice index for s=6

A lattice quotient of order M requires seven tags with all 42 ordered nontrivial differences distinct. The abelian groups of orders 43 through 47 are cyclic except for the additional options C22×C2 at 44 and C15×C3 at 45. Translating the seven tags to include zero loses no candidates. The replay exhausts the remaining choices in these seven groups and finds the first success modulo 48: {0,1,3,15,20,38,42}. Thus the exact lattice index is 48, and lifting residues as in the prime-power construction proves B/D≤48r+O(1). The lower bound for arbitrary monomial packings is the strict gap above 43, not a lower bound of 48.

```js
function findSet(m,k,size) {
 const M=m*k, used=new Uint8Array(M), A=[0];
 const sub=(x,y)=>((x%m-y%m+m)%m)+m*((Math.floor(x/m)-Math.floor(y/m)+k)%k);
 let nodes=0;
 function go(st){
  ++nodes;if(A.length===size)return [...A];
  for(let v=st;v<M;v++){
   const ds=[],seen=new Set();let ok=true;
   for(const x of A){const d=sub(v,x),e=sub(x,v);if(d===e||used[d]||used[e]||seen.has(d)||seen.has(e)){ok=false;break;}seen.add(d);seen.add(e);ds.push(d,e);}
   if(!ok)continue;
   A.push(v);ds.forEach(d=>used[d]=1);const r=go(v+1);if(r)return r;A.pop();ds.forEach(d=>used[d]=0);
  }return null;
 }
 const set=go(1);return {m,k,size,set,nodes};
}
const groups=[[43,1],[44,1],[22,2],[45,1],[15,3],[46,1],[47,1],[48,1]].map(([m,k])=>findSet(m,k,7));
if(groups.slice(0,-1).some(a=>a.set)||!groups.at(-1).set)throw Error("lattice minimum");
const planes=[2,3,4,5].map(q=>findSet(q*q+q+1,1,q+1));
if(planes.some(a=>!a.set))throw Error("plane control");
console.log({groups,planes,nodes:groups.reduce((s,x)=>s+x.nodes,0)});
```
