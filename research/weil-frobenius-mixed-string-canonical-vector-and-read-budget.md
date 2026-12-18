# Mixed characteristic-two strings: one canonical vector and an exact threshold bank

The [homogeneous depth test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a52acc8bec505ae21f31aa7e845fdd37f93c31f7/sources/littlewood-frobenius-char2-homogeneous-diagonal-depth.md) uses the last odd return on the whole primary. For mixed lengths, that single number loses information. The full invariant is [Hesselink's index function, §§1.3, 3.8–3.9](https://pure.rug.nl/ws/files/3439006/1979MathZHesselink.pdf). This note implements it through a single named vector and prices the required fixed threshold reads at the actual string lengths.

## The intrinsic mark

Over the algebraic closure K of F₂ let B be nondegenerate alternating and N a B-self-adjoint nilpotent primary. The quadratic function B(x,Nx) has zero polar form, so over K its square root is K-linear. Define c by B(x,c)=sqrt(B(x,Nx)). Self-adjointness gives

    sqrt(B(x,N^(2s+1)x)) = B(x,N^s c).

Accordingly the indicator that this odd return vanishes on ker N^m is exactly the indicator that N^s c belongs to im N^m. This is an augmented-rank test (append N^s c to N^m). The first s with membership is Hesselink's χ(m). Equivalently the same table is the ordinary image-height sequence of the single canonical vector c. By Hesselink, Jordan type and that sequence classify the unmarked symplectic primary; in particular forgetting the form but retaining the ordinary GL-isomorphism type of (N,c) loses no unmarked symplectic orbit data. This does not claim that an additional independently named vector needs only one height sequence.

For self-adjoint A, distinct generalized eigenspaces are orthogonal and nondegenerate (use Bezout and self-adjointness of polynomials in A). Jordan data and these threshold profiles must match along coefficient-Frobenius orbits. They are sufficient for conjugacy over K by taking the direct sum of the primary conjugators. The ambient symplectic group over the finite field is connected, so Lang's theorem then gives a rational representative of the geometric orbit. We do not assert uniqueness of a rational orbit inside that geometric orbit.

## The sharp first missed global return

Take N with strings (4,2,2). On the length-four cyclic summand, B(e_i,e_j)=1 exactly for i+j=3, where N e_i=e_(i+1) with final value 0. On the length-two pair, set R=K[t]/t² and take the coefficient of t in the R-pairing with matrix [[0,1],[1,d]], d=0 or 1. Both forms are alternating and nonsingular as K-forms. Both have the same longest odd return j=3 on the whole space. But χ(2) is 0 for d=0 and 1 for d=1; χ(4)=2 on both. The length-four part cannot affect χ(2), since its ker N² lies in im N² and the corresponding odd return is shifted up by four. Put these types at α and α² in F₄ to get the first Frobenius failure at total dimension 16 even with *all* global odd-return tests.

Sharpness: a discrepant actual string length m must lie below the maximum, since global tests fix χ there. Hesselink's admissibility conditions force χ(m)=m/2 if the multiplicity of m is odd. The smallest eligible m is therefore 2 with multiplicity at least two. A larger length-three string occurs in pairs, costing six more dimensions; any larger length already costs at least four. If m≥3 the two strings alone cost at least six, and the larger length costs at least four, so it cannot give a smaller example. Conjugate distinct eigenvalues cost two such primaries.

## Exact fixed bank at the named lengths

Write the distinct lengths in increasing order. Let F be the lengths with odd multiplicity (all even). The rules in Hesselink 3.9, characteristic two with c=0 in his notation, are: the integer χ(m) lies between 0 and floor(m/2), is forced to m/2 on F, and the consecutive difference for m<n is between 0 and n−m. Thus define

    L(m)=max(0, max_(v∈F) [v/2−max(v−m,0)]),
    U(m)=min(floor(m/2), min_(v∈F) [v/2+max(m−v,0)]).

Omit the inner terms if F is empty. These are the pointwise extreme feasible profiles: each constituent function is nondecreasing and 1-Lipschitz on the integer line, so their minima and maxima are also, and both respect each forced value. Use the tests χ(m)>s for L(m)≤s<U(m). Exactly Σ_m (U(m)−L(m)) such tests are necessary and sufficient in a **fixed bank of these individual thresholds at actual lengths**.

For necessity, fix m and s in the indicated range. Both s and s+1 are feasible by imposing them as an extra bound; equivalently clamp the profile L from below by the tent s−max(m−x,0) (or use s+1). The tent does not exceed U by monotonicity and its slope ceiling. Make the two profiles coincide off m: to the left, use the left part from the (s+1)-profile, clipped above at s; to the right, use the right part from the s-profile, clipped below at s+1. Monotonicity and the slope cap survive clipping. Clipping stays in [L,U] on those shores since the s-profile already has left values ≤s and the (s+1)-profile already has right values ≥s+1. The nearest gaps to m are positive integers, so each clipped end fits both values s and s+1 at m. The resulting pair can differ only at this one threshold. The argument does not price off-length queries, adaptive search, or joint rank probes.

## Archive links and replay

The [square-zero characteristic vector](https://github.com/eliottcassidy2000/absolute-shtuka/blob/da425b55d28b59b45ec0fa5049017f91870729a6/sources/frobenius-char2-square-zero-one-mark-characteristic-vector.md) suggests making the scalar-valued test an intrinsic mark; the [named image-height test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/24726a7140325b981bb5286cf9dd5a4b50a03e97/sources/littlewood-frobenius-polarized-one-mark-height-depth.md) supplies the flag; the [Witt divided-square card](https://github.com/eliottcassidy2000/abstract-structures/blob/eab49aba3267be6801ffb60fc597745779db96b9/abstract-concepts/witt-divided-square-common-frame-obstruction.md) is a parallel case where linked maps recover what unnamed returns forget. None of these tests constructs global gluing.

For even primary dimension through 20 the enumeration gives 642 partitions, 1214 admissible profiles, and 522 required threshold positions summed over the partitions. The first global collision is the displayed partition.

```js
function* parts(n,m=1,p=[]){if(!n){yield p;return;}for(let j=m;j<=n;j++)yield* parts(n-j,j,[...p,j]);}
let types=0,profiles=0,pivots=0,first=0,example=null;
for(let n=2;n<=20;n+=2)for(const p of parts(n)){
 const m=[...new Set(p)],cnt=m.map(t=>p.filter(k=>k===t).length);if(m.some((t,i)=>t%2&&cnt[i]%2))continue;
 const F=m.filter((t,i)=>cnt[i]%2),l=m.map(t=>Math.max(0,...F.map(v=>v/2-Math.max(v-t,0)))),u=m.map(t=>Math.min(Math.floor(t/2),...F.map(v=>v/2+Math.max(t-v,0))));
 const ps=[];function add(a){const i=a.length;if(i===m.length){ps.push(a);return;}const last=a[i-1]||0, d=i?m[i]-m[i-1]:m[i];for(let z=l[i];z<=u[i];z++)if(last<=z&&z<=last+d)add([...a,z]);}add([]);types++;profiles+=ps.length;
 const seen=new Map();for(const a of ps){const z=a.at(-1);if(seen.has(z)&&!first){first=n;example=[p,seen.get(z),a];}seen.set(z,a);}
 const keys=new Set(ps.map(a=>a.join(",")));for(let i=0;i<m.length;i++)for(let s=l[i];s<u[i];s++){
 if(!ps.some(a=>{if(a[i]!==s)return false;const b=a.slice();b[i]++;return keys.has(b.join(","));}))throw Error("nonsharp");
 pivots++;
 }
}
console.log({types,profiles,pivots,first,example});
```
