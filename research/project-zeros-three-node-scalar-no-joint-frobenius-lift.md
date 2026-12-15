# The Project Zeros scalar three-node order has no joint Frobenius lift

This tests the scalar comparison order from the [integral three-node jet note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3a4210b1cabea32de6f3b4f2adbd7e6fa4943ea4/sources/hadamard-project-zeros-three-node-integral-jet-20261215.md), not the projective Lean model. The [source adapter audit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ff978a1f237646e8a5b15569578ec1b694ccc4c7/sources/heraclitus-project-zeros-three-node-shared-representatives-small-primes-20261215.md) concerns a split with a shared representative and independent addendum. It never asserts a multiplicative interpolation map or a Frobenius lift.

Let f=t(t−2)(t−3) and A=Z[t]/f. In the order embedded in Z³ under evaluation, the conditions are b≡a mod 2 and c≡a mod 3. An endomorphism of the unital Z-algebra A is determined by x=image(t). Since A embeds in Z³, f(x)=0 says that each coordinate of x is one of 0,2,3. Thus the endomorphism list is
```
(0,0,0) (0,0,3) (0,2,0) (0,2,3)
(2,0,2) (2,2,2) (3,3,0) (3,3,3).
```
Only (0,2,3) is an automorphism: on rational points an automorphism permutes the nodes and it must preserve the 2-glued pair {0,2} and 3-glued pair {0,3}. Locally the corresponding swap is available at each bad prime, but there is no nontrivial global automorphism.

## Frobenius: two local lifts, no single integral one

At p=2 or 3 the completed algebra is a product of a two-point glued order and an independent isolated factor. Write the pair as (a,a+pδ). Mod p its algebra is dual numbers, and Frobenius fixes the residue a and kills δ. The local lifts are exactly the two collapses onto one of the colliding nodes; on pair data they are (a,δ) ↦ (a,0) or (a+pδ,0). The isolated factor stays fixed. Indeed an algebra lift can only select one of the original roots in each generic coordinate, and compatibility with visible special-fiber labels forces selections within each component. If the two pair selections differ, the divided difference is retained up to sign, not killed.

There is a unique **integral** lift of Frobenius at each prime separately: (0,0,3) at 2 and (0,2,0) at 3. This follows from the list, or from the gluing condition at the other prime. They are not the same endomorphism. In fact requiring the visible reduced labels to be fixed at both primes already forces image(t) coordinatewise congruent to t modulo 6. Since the three labels are distinct mod 6, only the identity can do that. It retains the nilpotent direction at both primes and hence is not Frobenius at either. This is a literal gluing obstruction **in the scalar order**, not a claim about the original source's arithmetic geometry.

## Independent multiplication test at the target 6

The degree <3 remainder always defines a Z-linear evaluation at n. It defines an algebra map A→Z/p^k **iff** f(n)≡0 mod p^k. Necessity is the source relation; equivalently t³=5t²−6t compares at 6 as 216 vs 144. Sufficiency is the universal property of the quotient. Since f(6)=72, the exact multiplicative lifetimes are 2³ and 3², with failure already mod p at every good prime p≥5. At 2 and 3 the terminal targets 6 mod 8 and 6 mod 9 cannot even be changed by the next digit to prolong multiplicativity.

For k≥3 the full mod-p^k target set at p=2 or 3 consists of the isolated root mod p^k and the two discs mod p^(k−1) around the colliding roots, hence 2p+1 targets. In the colliding class, reaching precision k≥3 forces one of the two differences to have valuation ≥2; the other then has valuation exactly 1. In the isolated class the other differences are units. This proves the discs and shows that a target extends one level iff it already agrees with an exact root mod p^k. Consequently the inverse limit has just the three original targets: the extra positions at each finite level are terminal. This is separate from the first-jet loss of the n=6 linear reader.

```js
const out=(()=>{
const roots=[0,2,3],f=x=>x*(x-2)*(x-3);
const perms=roots.flatMap(a=>roots.filter(b=>b!==a).map(b=>[a,b,roots.find(c=>c!==a&&c!==b)]));
const all=roots.flatMap(a=>roots.flatMap(b=>roots.map(c=>[a,b,c])));
const p2=([a,b,c])=>(b-a)%2===0,p3=([a,b,c])=>(c-a)%3===0;
const groups=[perms.filter(p2),perms.filter(p3),perms.filter(x=>p2(x)&&p3(x))];
const sizes=[2,3,5,7].map(p=>Array.from({length:p<5?8:4},(_,j)=>{
 const k=j+1,m=p**k;let good=[];
 for(let n=0;n<m;n++)if(f(n)%m===0)good.push(n);
 if(p<5&&k>=3){
  const one=p===2?2:3,iso=p===2?3:2;
  const expected=good.filter(n=>n%p**(k-1)===0||(n-one)%p**(k-1)===0||(n-iso)%m===0);
  if(good.length!==2*p+1||expected.length!==good.length)throw Error("target discs");
  if(k>=4&&String([...new Set(good.map(n=>n%(m/p)))].sort())!==String(roots.slice().sort()))throw Error("lift image");
 }
 return good.length;
}));
const ends=all.filter(x=>p2(x)&&p3(x));
const visible=(x,p)=>x.every((y,i)=>(y-roots[i])%p===0);
const lift2=ends.filter(x=>visible(x,2)&&x[0]===x[1]),lift3=ends.filter(x=>visible(x,3)&&x[0]===x[2]);
return {groups,endomorphisms:ends,sizes,defect:f(6),lift2,lift3};
})();
if (String(out.lift2)!=="0,0,3"||String(out.lift3)!=="0,2,0"||out.defect!==72||out.groups[2].length!==1)
 throw Error("gluing or target mismatch");
```

Archive distinctions: [frieze trace and signed-wedge certificates](https://github.com/eliottcassidy2000/math/blob/main/research/frieze-trace-primality-certificate-signed-wedge-and-ph.md) motivates keeping the hidden mark separate from the visible quotient; the level-11 Hodge/Frobenius pair is a separate analogy for retaining a direction that a coarser read forgets. The [1/8 wedge idempotent and frieze note](https://github.com/eliottcassidy2000/math/blob/main/research/wedge_idempotent_frieze_factoring_and_alternation.md) distinguishes local factors from a global product certificate; [the shared Smith read](https://github.com/eliottcassidy2000/math/blob/f7dda56f7f695bccf1f6e48f15145e393a19a01f/research/gilbreath-verdict-newton-shared-label-smith-modulus.md) distinguishes compatible local reads from a shared witness. None provides the missing global absolute-shtuka construction.
