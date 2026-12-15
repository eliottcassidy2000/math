# Ramified projective precision: the graded determinant profile for v_p(n)=1

Extend [Hadamard's unramified projective digit count](https://github.com/eliottcassidy2000/math/blob/cf137a55b70ab0d6cf0af4ef2238db6400b68c97/research/witt-projective-precision-exact-digit-fiber-size.md) to a ramified base with unramified coefficient extension. This counts fibers of projective SL repairs, assuming a compatible profile exists. It is not Hardy's or Cauchy's test of a prescribed scalar return, and does not assert what the [released Witt completion](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/6cd08d175195207308b14c6d8a38d16fb4e7ab42/Edition/P/NumberFields/W/WittFrameCompletionAndFiltrationLimits.lean#L93-L161) supplies.

Let R be the ring of integers of the unramified degree-m extension of a p-adic base with residue size q. Use the base uniformizer π and e=v_π(p). For divisor t of m, S_t is the fixed ring with residue size q^t. Fix n with v_p(n)=1 and put H=pe/(p−1). Filter principal units by U_h=1+π^hR. At depth h≥1 the possible leading coefficients over R of an n-th power which already belongs to U_h are:
- h<H, p∣h: all;
- h<H, p∤h: zero only;
- h=H an integer: image of x↦x^p+ūx, with u=p/π^e;
- h>H: all.

Indeed on principal units the prime-to-p part of n is an automorphism, and a unit with n-th power in U_h has trivial n-th power in its Teichmüller part. The binomial formula for (1+π^a x)^p has competing leading depths pa and e+a; away from equality the winner is strict. When h>H, e+a=h dominates for a=h−e; successive approximation uses this at every following digit. At equality the displayed additive polynomial retains both terms, and the deeper unit group already consists of powers. This is the usual filtered-unit calculation (see also [Caruso, §1.2](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/caruso-x.pdf#page=16)).

## Fixed-field restriction and lifting

For an ambient residue obstruction at h=H, the restriction to S_t is nonzero iff −ū has a (p−1)-st root θ in the residue field of S_t and p∤m/t. If it has no such root in S_t, the additive map on that field is invertible. If it does, substituting x=θz gives θ^p(z^p−z), so the ambient restriction is the absolute trace of the scaled coefficient, and on S_t that trace multiplies by m/t. This condition includes p=2, where a (p−1)-st root always exists. If H is not an integer there is no trace layer.

If a fixed-field unit is an n-th power upstairs modulo π^j, it lifts to a fixed-field unit that is an n-th power upstairs exactly. Its Teichmüller part is already an n-th power upstairs and stays fixed. Remove that part, then match the requested principal digits in increasing order, using only fixed-field units that are exact ambient powers. Below H a nonzero usable digit has h divisible by p and its leading coefficient is matched by a pth power of a fixed-field unit of depth h/p. At h=H choose the fixed-field unit 1+π^h A with the required leading residue; it is an ambient power because that residue is in the additive image and all deeper units are powers. Above H the same choice works without a trace restriction. At each step divide the target by the matched unit; the residual is still an ambient power modulo the original precision. This proves surjectivity, including when the critical coefficient is permitted upstairs but is not a pth power in the fixed ring itself.

## The digit count

For j≥2 let h=j−1. Let δ(t,h) be tf when h<H and p∤h, where q=p^f; let δ(t,h)=1 at h=H with the fixed-field trace restriction above; otherwise let it be zero. An infinitesimal projectively fixed matrix is [I+π^hX] for X over F_(q^t), modulo scalar matrices. Its determinant has leading coefficient tr(X). This trace is invariant under adding a scalar since p∣n, and is surjective. Thus the relative stabilizer has size p^[tf(n²−1)−δ(t,h)] at digit j. The lifting lemma above makes reduction of its SL-admissible projective classes surjective: lift a projective class to GL_n(S_t) and correct its determinant by a diagonal unit which is identity at the old precision. Consequently, for full coefficient fixed degree b and active fixed degree b_j, the number of additional full repaired tuple values at digit j is
```
p^[ f(b_j−b)(n²−1) − δ(b_j,j−1) + δ(b,j−1) ].
```
This conditions on a compatible earlier tuple within an admissible profile; active stabilizers move the frame without changing the retained requests, and full stabilizers are precisely the lifts giving the same full tuple. This does not compare arbitrary scalar representatives. The proof uses finite étale descent/Hilbert 90 for projective invariant matrices [as in the unramified source](https://stacks.math.columbia.edu/tag/0CDQ); the coefficient extension, unlike the base, is unramified.

**Example.** Over the unramified degree-six extension of Q₂(i) keep the order-three clock exact in rank two, reading the other generator only at the first digit. Use the identity coefficient matrices to see that the profile is admissible. Here e=2, b=1, b_j=2, and the ambient degree over the active fixed ring is three, which is odd. The free bits per next digit are **2, 3, 2, 2, 3, 3, …** at j=2,3,4,5,6,7,… . Digits 2 and 4 are lost to the missing odd valuation layers, digit 3 is unrestricted, and digit 5 has exactly the trace toll. The full group has even residue extension degree and does not pay that trace toll. This is not a single exceptional digit after ramification. The separate norm obstruction for an actual nontrivial scalar return is a different question.

**Exact small replay of the square layers.** The following enumerates principal square values modulo (1+i)^7 in Q₂(i) and its unramified quadratic extension, using integers in the basis 1,w,i,iw, w²+w+1=0. It checks the graded counts, not the matrix orbit count that was proved above.

```js
function squareGrades(j,m) {
 const z=[0,0,0,0], digs=m===1?[[0,0],[1,0]]:[[0,0],[1,0],[0,1],[1,1]];
 const add=(a,b)=>a.map((x,i)=>x+b[i]), timesPi=([a,b,c,d])=>[a-c,b-d,a+c,b+d];
 const mulW=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d]; // w²+w+1=0
 const mul=(a,b)=>{const x=mulW(a.slice(0,2),b.slice(0,2)),y=mulW(a.slice(2),b.slice(2)),u=mulW(a.slice(0,2),b.slice(2)),v=mulW(a.slice(2),b.slice(0,2));return [x[0]-y[0],x[1]-y[1],u[0]+v[0],u[1]+v[1]];};
 function digit(x){return [(x[0]+x[2])&1,(x[1]+x[3])&1];}
 function divide(x){const [a,b,c,d]=x;return [(a+c)/2,(b+d)/2,(c-a)/2,(d-b)/2];}
 const levels=Array.from({length:j},()=>new Set()); let words=[z];
 for(let s=0;s<j;s++){words=words.flatMap(x=>digs.map(([a,b])=>add(timesPi(x),[a,b,0,0])));}
 for(const w of words){if(digit(w).join()!= "1,0")continue;
  let u=mul(w,w);u[0]--;
  for(let h=0;h<j;h++){const d=digit(u);if(d[0]||d[1]){levels[h].add(d.join());break;}u=divide(u);}
 }
 return levels.slice(1).map(s=>s.size+1);
}
const got = [squareGrades(7,1),squareGrades(7,2)];
if (JSON.stringify(got)!=="[[1,2,1,1,2,2],[1,4,1,2,4,4]]") throw got;
```
