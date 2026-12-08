# Base eleven, fifth powers, the Tate chart, and the marked 105 lift

This continues [all-base digit powers](all_base_digit_powers_modular_mixing_and_basins_20261208.md), [the modular recursion dictionary](marked_modular_clock_recursive_dictionary_20261208.md), [the golden signed pentagon](binary_39_alternating_63_golden_triples_20261206/README.md), [the old bad-prime 105 group](level11_bad_prime_paley105_20261206/README.md), and [29/105/210](golden_29_105_210_euler_clock_20261205/README.md).

## 1. Fifth powers really are the split nodal group map at eleven

Write each unit u mod 11 uniquely as (-1)^epsilon 3^j, j mod5; 3 has order five. Then u^5=(-1)^epsilon, while u^3 keeps epsilon and reindexes j→3j. This reads the split C₂×C₅ group. The numerical addresses are
  2=−3², 4=3⁴, 8=−3, 6=−3³
mod 11. So the (2,4,8) route uses generator powers, while the step 3 of (2,3,6) adds one pentagonal phase with no sign change; multiplying by 6 flips the sign while adding three phases. The fifth report forgets all phases, keeps the sign, and sends 0 to 0.

On E=X₁(11), y²+y=x³−x², the bad prime 11 is split multiplicative, minimal discriminant −11, newform coefficient a₁₁=+1. Translate the nodal point (8,5) to the origin: the reduced equation is Y²=X²(X+1). Normalize by t=Y/X, then u=(t+1)/(t−1) identifies the smooth group with F₁₁^×, taking infinity to 1. The two nodal branches are u=0,∞. Thus the digit map d↦d⁵ mod 11 is literally multiplication by 5 on this smooth group for nonzero digits. It is not the base-eleven integer digit sum itself nor the good-prime Frobenius on E[5].

Use the trace chart x=u+u⁻¹. Multiplication by five on u corresponds exactly to the determinant-one return trace
   D₅(x)=x⁵−5x³+5x.
At the split prime 11 the golden roots of u²−u−1 are 4 and 8, of orders 5 and 10 respectively. Their traces are 7 and 4, and D₅ gives 2 and −2. A real golden pentagon return uses this same trace identity; it does not require D₅(x)=x⁵ mod11 in the trace coordinate. In fact D₅ collapses the six split trace values to ±2 (three each), but permutes the five genuinely nonsplit values because the norm-one group over F₁₂₁ has order 12 and gcd(5,12)=1.

On the old selected ten marked cut states, golden cubing has coordinates (epsilon,j)↦(epsilon+1,3j) after choosing the origin, with the two sheets reading 1 and 11 paths. Under the nodal unit labeling its exact model is **signed cubing** u↦−u³, not cubing alone. Fifth power reads just the two signs and discards the five phase labels. This is a conjugacy of the selected labeled permutation, not an assertion that the nodal smooth group acts by automorphisms of a fixed tournament.

## 2. Center the actual 3-cycle before taking the mark

Use g(z)=(z²−29)/4, the 4-scaled version of x²−29/16. It cycles −7→5→−1→−7 and g³ has multiplier 35/8. The center is −1; w=z+1 gives G(w)=(w²−2w−24)/4 and the orbit −6→6→0→−6. At 11, w⁵ on those states gives 1→−1→0→1, an honest bijection of the cycle to the signed triple on F₃. In contrast z⁵ on the old uncentered points gives 1,1,−1, merging two positions. The centered zero is a marked nodal-branch parameter, not another point of the smooth torus. At 3 the integral model reduces all three centered states to zero, and at 2 the rational map has a denominator; the same-observation conjugacy only applies on the indicated 11-adic residue cycle (and similar primes with the right sign condition).

Outside that orbit, fifth colors do not determine their next color. For example centered states 1 and 3 both have h=1, but h(G(1))=−1 and h(G(3))=1. Over all eleven states the numbers of forward-history classes from one, two, three observations are 3,6,8 and then stay at eight. The eventual classes are singletons except {4,5,9} and {6,7}. The short signed cycle is faithful without further coordinates; the whole chart is not.

## 3. The positional base-eleven scan is the actual local image on E[105]

At bad prime 11, the Tate parameter has valuation 1. On geometric E[105] choose the basis of a primitive 105th root of unity and a 105th root of the Tate parameter. The roots of unity are unramified and arithmetic Frobenius multiplies their exponent by 11. The 105th-root extension has full inertia translations (Eisenstein after passing to the maximal unramified field), so one can choose the Frobenius lift with zero translation. The local image is
  G_105 = {r↦11^k r+u mod 105} = C₁₀₅ ⋊ ⟨11⟩
in the finite projective chart of vectors normalized to second coordinate 1. Positional scan in base 11 uses digit maps r↦11r+d. Digits 0 and 1 already generate **exactly** the same affine group (their quotient is translation by one). Thus the positional part of the digit automaton and the local Tate action have the same named transformations. The fifth-power sum is an additional output coordinate, not part of the local Galois representation.

CRT gives 11≡−1 mod3, 1 mod5, 4 mod7. The mod7 multiplier 4 cycles {1,2,4} in the opposite direction to 2. The mod3 factor has order 2, and the mod7 factor has order 3, so the positional order on 105=3·5·7 is 6, while 5 is fixed. Thus
  G_105 ≅ S₃ × C₅ × (C₇ ⋊ C₃), order 630.
The old local group on E[35] was C₅×(C₇⋊C₃), order 105. The new S₃ is precisely the kernel of forgetting the 3-coordinate, not a Hamiltonian count. Its three-cycle, translation by 1 mod3 fixing mod35 (global translation by 70), models exactly the normalized signed orbit (1,−1,0) above. This is an identification of three marked states, not a global conjugacy of the rational map with Galois action.

For the actual digit-power scanner keep (r,s) and apply (11r+d,s+d⁵) mod105. Its whole generated group has the form
  (r,s)↦(11^k r+u,s+w),   w≡u mod5.
Proof: digit 0 is pure Frobenius; digit 1 after removing that linear part gives simultaneous translation (1,1). Conjugating it by Frobenius and subtracting gives (10,0), and digit 2 minus twice digit 1 gives (0,30). Hence the independently disposable marks on 3 and 7 are all generated: gcd(10,105)=gcd(30,105)=5. Conversely every digit respects equality mod5. The projection to G_105 has central C₂₁ kernel, and splits by w=21u mod105 (21 is 1 mod5 and 0 mod21), giving total group G_105×C₂₁ of order 13230. In particular the extra report is not redundant even though its mod5 share is forced. There is an explicit **zero-report inertia word**: base-eleven digits 002382 have input 3115=70 mod105, shift 11^6=1 mod105, and fifth sum 33075=0 mod105. It realizes the normalized three-cycle's translation without moving the report register.

## 4. The integer fifth-power dynamics is a different fourth layer

The universal invariant from the digit-power theorem is G(11,5)=10, not 105 and not 11. Exact mod 11 signs are digit contributions to an additive report, not a conserved integer phase. Exhaustion through 600000 is sufficient: for seven or more base-eleven digits k·10⁵<11^(k−1), and the region of at most six digits maps into this closed core. It gives 49 positive cycles and 205 positive periodic integers; the longest cycle length is 38.

A simple exact cycle relay places 105 and 5 on the same side: 105 reads digits (9,6) and maps to 66825, on the cycle (66825,9075). Both entries are multiples of 11, so adding one to the final digit lifts the entire cycle to (66826,9076), reached from 6. This is a true bijection of cycles because changing a low digit 0 to 1 adds one to the fifth report without carrying. It also pairs the fixed points 275 and 276. It is distinct from the 2↔4↔8 multiplicative clock; both the small integer 2 and the small integer 8 reach nine-cycles here, but they are different cycles. The numbers 1105 and 3315 both enter the same four-cycle (115585,167705,301025,199595), first merging at 133825. This differs from using 1105 and 3315 as *bases* in the previous cube example.

## Replay
```js
const mod=(x,m)=>(x%m+m)%m;
const pow=(x,k,m)=>{let v=1;while(k--)v=mod(v*x,m);return v;};
const D=x=>mod(x**5-5*x**3+5*x,11);
const h=x=>pow(x,5,11);
const G=x=>mod(3*(x*x-2*x-24),11);
const labels=Array.from({length:11},(_,i)=>i);
const C=(n,b=11,e=5)=>{let a=0;for(;n;n=Math.floor(n/b))a+=(n%b)**e;return a;};
let selected=Array.from({length:6},(_,k)=>pow(11,k,105));
let cert=null;
for(let n=70;n<11**6;n+=105)if(C(n)%105===0){let ds=[];for(let k=n;k;k=Math.floor(k/11))ds.unshift(k%11);cert=[n,ds,C(n)];break;}
function orbit(n){let a=[],s=new Map;while(!s.has(n)){s.set(n,a.length);a.push(n);n=C(n);}return [a.slice(0,s.get(n)),a.slice(s.get(n))];}
function census(){let B=600000,v=new Uint32Array(B+1),s=new Uint32Array(B+1),cs=[];
for(let n=1;n<=B;n++){v[n]=v[Math.floor(n/11)]+(n%11)**5;if(v[n]>B)throw Error('bound');}
for(let n=1;n<=B;n++){if(s[n])continue;let p=n;while(!s[p]){s[p]=n;p=v[p];}if(s[p]===n){let a=[p],y=v[p];while(y!==p){a.push(y);y=v[y];}let k=a.indexOf(Math.min(...a));cs.push(a.slice(k).concat(a.slice(0,k)));}}
cs.sort((a,b)=>a[0]-b[0]);let classes=Array.from({length:10},()=>[0,0]);for(let a of cs){classes[a[0]%10][0]++;classes[a[0]%10][1]+=a.length;}
return {nc:cs.length,nper:cs.reduce((n,a)=>n+a.length,0),long:Math.max(...cs.map(a=>a.length)),classes,fixed:cs.filter(x=>x.length===1).flat(),longStarts:cs.filter(x=>x.length>=20).map(a=>[a[0],a.length])};}
console.log(labels.map(x=>[x,h(x),D(x),G(x),h(G(x))]));
let parts=[h];for(let i=0;i<=4;i++){let u=new Set(labels.map(x=>{let a=[];for(let k=0;k<=i;k++){a.push(h(x));x=G(x);}return a.join();}));parts.push(u.size);}
console.log({prefixColors:parts.slice(1),selected,cert,census:census(),samples:[2,3,5,6,8,11,21,35,105,1105,3315].map(n=>{let [u,v]=orbit(n);return [n,u.slice(0,4),v.length,Math.min(...v)];})});
```

Sources: [Morton–Raianu, rational three-cycles](https://arxiv.org/abs/2105.07435); [LMFDB model 11.a3 and the associated newform](https://www.lmfdb.org/EllipticCurve/Q/11/a/3); [Tate uniformization notes](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf). Older distinctions: the [105-path switch](signed_frieze_cut_necklaces_20261206/README.md) is a rigid tournament, not a copy of this Galois move group; [the good-prime 19/37 clocks](elliptic_19_37_ternary_ferrers_20261208.md) are separate Tate/chart constructions.
