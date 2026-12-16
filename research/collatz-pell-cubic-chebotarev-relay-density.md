# Cubic separation gives a denser single-prime Pell reader

The [seventh-power Chebotarev reader](https://github.com/eliottcassidy2000/math/blob/7ec3d0deb99a4abe327d0cae6dcd9feace1dee35/research/collatz-pell-chebotarev-single-prime-all-marked-digits.md) provides density 1/(392Q) for a branch and any fixed finite list of named Pell digits at distinct primes q_i≥11, with Q their product. A **cubic filter with a quartic sign guard** gives another reader set of density **1/(72Q)**, more than five times larger. For q=37643 it supplies the explicit prime **20,778,937**, versus 131,750,501 for the earlier filter. Neither example is a least-reader claim.

Let U=5+2√6, V=√2+√3, S=6+√6 and R=conj(S)/S=(7−2√6)/5. Thus V²=U. Use split rational primes satisfying
```
 p ≡ 1 mod 24Q;
 V is nonsquare;
 U is a cube but R is not;
 U is not a q_i-th power, for every i.
```
The cubic condition prevents either sign of the conjugate ratio from belonging to <U>, since −1 is a cube. Matching square reads of the raw seed can then differ only by the overall sign. The nonsquare V condition forces U to be a square but not a fourth power: −1 is a square and the two square roots of U are ±V. As v₂(p−1)≥3, the order of U is divisible by 4, so the half-period sign preserves exponent parity. Every q_i divides the order, so the sign also preserves every requested digit. This is the same raw residue of the unchanged actual square-join seed.

## Independence and density

Work over F=Q(ζ_(24Q)). All base primes split completely there. The extension adjoining √V has degree 2 over F. Indeed, if the positive real root √V were in F, its field over Q would be a real Galois field because F/Q is abelian. But Q(V)=Q(√2,√3), as one sees from V and V⁻¹=√3−√2. Its automorphism negating both radicals sends V to −V, which would have to extend inside that real Galois field, an impossibility. The cubic roots of U,R give an independent C₃² over F: U is not a cube in F by the real-root nonnormality argument in the seventh-power proof, and R has valuation ±1 at the split primes over 5, unramified in F, while U is a unit. The degree-q_i extensions from the respective roots of U are nontrivial for the same real-root argument. Distinct prime-power degrees give a product of all three types of Kummer factors.

This compositum is Galois over Q. For √V, any conjugate of V lies in {V,−V,V⁻¹,−V⁻¹}, so its square roots are already available using i in F. For every odd root, base conjugation of U or R only inverts it or fixes it. All selected root-action conditions are invariant under conjugation. In the identity fiber over F there are exactly 2·prod(q_i−1) allowed lifts: one nontrivial quadratic action, trivial action on the cube root of U, two nontrivial actions on the cube root of R, and q_i−1 nontrivial choices at q_i. The full Galois group has order φ(24Q)·2·9Q, giving the density stated above by [Chebotarev](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=6).

## Example replay
```js
const p=20778937n,q=37643n,U=[5n,2n];
const md=x=>(x%p+p)%p;
function mul([a,b],[c,d]){return [md(a*c+6n*b*d),md(a*d+b*c)];}
function pw(x,e){let r=[1n,0n];for(;e;e>>=1n,x=mul(x,x))if(e&1n)r=mul(r,x);return r;}
function ok(x){if(!x)throw Error("certificate");}
for(let d=3n;d*d<=p;d+=2n)ok(p%d!==0n);
ok((p-1n)%(24n*q)===0n);
const R=mul([7n,-2n],pw([5n,0n],p-2n));
ok(pw(U,(p-1n)/4n).join()==="20778936,0");
ok(pw(U,(p-1n)/3n).join()==="1,0");
ok(pw(R,(p-1n)/3n).join()==="10389468,9050485");
ok(pw(U,(p-1n)/q).join()==="16123723,20389037");
```
This enlarges a sufficient Chebotarev family, not the sharp prime ceilings or the scope of the underlying Collatz witness.
