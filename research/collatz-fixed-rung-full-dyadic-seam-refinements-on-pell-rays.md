# The four penultimate suffix refinements all occur on each fixed rung

The [fixed-rung suffix boundary](https://github.com/eliottcassidy2000/math/blob/10fc99ca7ea99a826966c6b1a74dd09ff8005f16/research/heraclitus-collatz-common-suffix-fixed-rung-dyadic-boundary.md) requires the common five-move suffix 01011 for landings 4 and 5. At landing 3k−2, its exact seven-bit refinement depends on m mod 32, where B=2^(3k)m and m≡1 mod 8. **All four refinements occur on the actual marked Pell seeds at every fixed rung k≥7**, each infinitely often. At any one seed only its own refinement passes. The prohibition at landing 3k−1 still holds. These are seed/guard statements, not extra fresh-join witnesses.

## Full register on the actual ray

Use the [marked unit and branch residues](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md):
```
X_e+Y_e√6 = (1+√6)(5+2√6)^e,
B_e = (8·3^20 Y_e² + 92064214136)/14755320499.
```
The original integrality exponents are four residues modulo 14755320498, which has 2-adic valuation one. The signed dyadic branches have exponents 23573,64920,89109,130456 modulo 2^17. Holding any one parity-compatible integrality/dyadic pair fixed amounts to stepping by 2^17 times an odd integer. Any further compatible fixed odd-place exponent marks can remain fixed by enlarging only the odd multiplier.

Write U=5+2√6. For s≥1, U^(2^s) has second coordinate of valuation s+1 and first coordinate congruent to 1 mod 4. This starts with U²=(49,20), and squaring doubles the second coordinate times the (odd) first. Thus for U^(2^s n), n≠0, that valuation is s+1+v₂(n); odd powers preserve it by the binomial expansion (negative powers use conjugation). Taking the norm-one identity gives v₂(first coordinate −1)=2v₂(second coordinate). X and Y are odd. Hence in Y_(e+2^s n)−Y_e the term X_e times the second coordinate strictly dominates, and the sum of the two Y-values has valuation 1. It follows that
```
v₂(B_(e+2^s n)−B_e)=s+5+v₂(n).
```
For s=17 this is an isometry, after dividing by 2^22, from the exponent index to one whole B-disk. It is onto at every finite dyadic precision by injectivity between equal-sized residue sets. An odd multiplier in the stride changes none of this.

The four signed exponent classes give B modulo 2^22 in the order **2^21,0,0,2^21**, respectively. For k=7 the first and fourth classes thus give every odd m modulo all powers of two, with the event m≡1 mod 8 imposed afterward. For each k≥8 the second and third classes give every allowed m modulo all powers of two by holding v₂(B)=3k. Each prescribed finite residue has arbitrarily large positive indices. This also explains why holding one signed exponent branch fixed forever across different rungs can discard real seeds.

Finally the exact boundary formula is y≡23−4·3^(2k−1)m mod 128. As m runs through 1,9,17,25 modulo 32, these y are the four classes 11,43,75,107 in some order. The binary guard is true on its one selected seven-move ending; the final 3k−1 guard is still 3 mod 8. See the [residue-tree atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md), [shared cylinder card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/landing-cylinder-overlap-and-joint-square-conic.md), and [label-versus-coordinate lift](https://github.com/eliottcassidy2000/math/blob/dd3c16c0e1c1d05a1fa292fef8b79d6814be5f75/research/collatz-8191-square-sharp-degree312-three-digit-lift.md): filling a disk and retaining one fixed dyadic address are distinct claims.

```js
const M=2n**22n,J=3n**20n;
function mul([x,y],[a,b]){return [(x*a+6n*y*b)%M,(x*b+y*a)%M];}
function Y(e){let a=[5n,2n],r=[1n,1n];for(;e;e>>=1n,a=mul(a,a))if(e&1n)r=mul(r,a);return r[1];}
const w=[23573n,64920n,89109n,130456n].map(e=>(8n*J*Y(e)**2n+92064214136n)%M);
if(w.join()!=="2097152,0,0,2097152")throw Error("branch");
```
