# Exact denominator budget for mixed-prime schedules

The [single-prime binomial count](https://github.com/eliottcassidy2000/math/blob/6fb6a619b4d6b4016ba19434f20adef862998f47/05-knowledge/results/hardy_frobenius_binomial_denominator_depth_20261212.md) and [partial-map domain witness](https://github.com/eliottcassidy2000/math/blob/79bc332c47ef580c8cd4819b089c5513582ab7a5/research/one_path_escape_finite_type_boundary_and_order_20261212.md) combine into a sharp cost for an entire mixed-prime schedule. Counts below are geometric points over characteristic zero on a one-dimensional quotient torus, not multiplicities or conditions for a shtuka to exist.

Write R_m={z∈C*: z^m=λ}, where the marked binomial unit excludes z=λ. For a sequence of powers the excluded set is the union of the R_m at the prefix products m, including m=1.

## Torsion determines all overlaps

If λ has multiplicative order r, a nonempty finite bank of indices m_i has an intersection of size g=gcd(m_i) exactly when all m_i/g are congruent mod r, and has no intersection otherwise. Indeed, put a_i=m_i/g. A common solution must satisfy λ^(a_i−a_j)=1 by comparing two powers of z^g. Conversely, if the a_i share a residue c mod r, the fact that gcd(a_i)=1 makes c invertible mod r (with r=1 trivial). Set z^g=λ^(c^−1). This solves every equation. It is the only possible value of z^g by Bézout, and has exactly g distinct preimages. For a non-torsion λ, different m have disjoint sets, since a common point for unequal m would be a root of unity. This also gives an inclusion-exclusion formula for the exact cost of a bank not totally ordered by divisibility.

For one schedule, prefix products form a divisibility chain. Write m=u v, where every prime factor of u divides r and gcd(v,r)=1. Two prefixes lie in the same bucket exactly when they have the same pair (u, v mod r). For m|n, their root sets overlap iff n/m≡1 mod r, which is precisely the bucket equality. In that case the smaller root set is contained in the larger. Therefore **keep just the largest prefix in every bucket**. The denominator degree is the sum of these largest prefix products. The rule holds for any list of integer powers greater than one, not just primes.

## Sharp order effect for the directed triangle

For the triangle binomial 1+z, r=2, so the buckets are just the number of squarings already performed. Let A be the total number of squarings, and let M_a be the odd part at the last prefix that has performed a squarings. For full odd part M=M_A, the degree is ∑_(a=0)^A 2^a M_a. Thus:

- Minimum: 2^A M + 2^A − 1, with all squarings before all odd factors.
- Maximum: (2^(A+1) − 1)M, with all odd factors before all squarings.
- Locally, moving an odd step p from just after a squaring to just before it adds (p−1) times the preceding prefix product. All other buckets are unchanged.

For example, the same final power 6 costs 7 excluded points in order (2,3) and 9 in order (3,2), whereas the direct power costs 7 including the initial open condition. If λ=1 instead, every prefix belongs to a single bucket and the order does not affect the budget. For 1+z^g in the primitive quotient coordinate each count is multiplied by g, because the map z↦z^g has exactly g distinct preimages per point in characteristic zero.

These results distinguish commuting powers from preservation of their unit domains. Retaining the zero boundary eliminates this budget but no longer preserves the distinguished path weight as a unit. The bucket rule checks the cyclotomic case only; it does not imply descent across places.

## Exact replay

The grid contains all candidate roots for each schedule because each prefix divides the last product. Count grid points using only integer congruences.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function lcm(a,b){return a/gcd(a,b)*b;}
function check(r,fs){
 const m=[1];for(const p of fs)m.push(m.at(-1)*p);
 const D=r*m.at(-1);
 let exact=0;for(let k=0;k<D;k++)if(m.some(t=>(k*t)%D===(D/r)%D))exact++;
 const d=new Map();
 for(let t of m){let v=t,g;while((g=gcd(v,r))>1)v/=g;d.set((t/v)+"|"+(v%r),t);}
 const formula=[...d.values()].reduce((x,y)=>x+y,0);
 if(exact!==formula)throw Error(JSON.stringify({r,fs,exact,formula}));
 return exact;
}
let checks=0;
function gen(w,d){if(!d){for(let r=1;r<=12;r++){check(r,w);checks++;}return;}
 for(const p of [2,3,5,7])gen([...w,p],d-1);
}
for(let d=0;d<=4;d++)gen([],d);
if(check(2,[2,3])!==7||check(2,[3,2])!==9)throw Error("order witness");
console.log({checks});
```
