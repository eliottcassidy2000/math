# The Collatz inverse clock, odd Moore cycles, and elliptic tables at 27
December 12, 2026. Eliott asked which appearances of 27 preserve a structure. [Hadamard's independent clock construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797097709533359) connects the predecessors of 41 to C₂₇, a rational rotation, and elliptic addition. Below are an all-target version and an exact Pythagorean subgroup filtration, together with a stronger matrix obstruction: **no tournament obtained from the cyclic 27-entry difference table has the Paley Gram matrix**, whichever orientation signs are chosen.

## 1. The excursion and the inverse clock are different

For the ordinary integer map, 27 first drops below 27 at step 96 (to 23), reaches 1 in 111 steps, and peaks at 9,232 at step 77. Exactly 41 steps are odd. The replay verifies those figures and checks that the previous maximum through seed 26 is 23 total steps. See [Lagarias's Collatz overview](https://arxiv.org/abs/2111.02635) for context, not an explanation of this individual orbit.

No residue class modulo 27 (or any odd modulus) forces even a finite forward parity word. For the half-step map T(n)=n/2 for n even and (3n+1)/2 for n odd, the first m parity bits biject with n modulo 2^m. Inductively the two lifts of an (m−1)-bit class modulo 2^m preserve the old bits and differ by an odd amount at the next reading, since each odd step contributes an odd numerator factor 3. By CRT all 2^m words occur equally often, in natural density, within any fixed odd-modulus progression. This does not assert the finite words control maximum height or total stopping time. Also 27 is a source of the odd-to-odd inverse graph for the simple reason that it is divisible by 3: (3x+1)/2^a is never divisible by 3. That is not peculiar to 27.

The **inverse** clock is exact at all ternary depths. For any odd target y with 3∤y, its odd predecessors are n=(2^a y−1)/3 for positive a of the required parity. Advancing a by two sends n→4n+1. Modulo 3^k, send n to the principal unit 1+3n modulo 3^(k+1): the update becomes multiplication by 4. Its order is 3^k because v₃(4^{3^j}−1)=j+1, by cubing. Thus every such y, not just 41, has a single inverse phase cycle on all 3^k residue states. At k=3, each residue selects exactly one a modulo 54. The natural table on these residue labels is the operation r⊕s=r+s+3rs modulo 27, transported from multiplication by 1+3r. This is not addition of the original integer seeds. [Lagrange independently gives the same residue law](lagrange_collatz27_inverse_moore_carousel_elliptic_dictionary_20261212.md) with an elliptic model over F₂₃, and [Cauchy separates the forward three-bit clock](cauchy_collatz27_moore_pythagorean_elliptic_group_dictionary_20261212.md) from this inverse cycle.

## 2. Pythagorean legs distinguish the three subgroup orders

For degree two the [Moore bound](https://www.combinatorics.org/ds14) is 1+2d. A connected 2-regular graph is a cycle, and C_(2d+1) attains the bound at diameter d. Thus C₂₇ has diameter 13, whereas the diameter-two case is C₅. For every odd cycle length n=2d+1, consecutive Euclid parameters (d+1,d) give a primitive triple with odd leg n, even leg 2d(d+1), and hypotenuse one larger. This is not a special property of 27.

For the leg n=3^k, factor (c−b)(c+b)=3^(2k). There are exactly k positive triples: for j=0,…,k−1 take factors 3^j and 3^(2k−j). After dividing by their common scale 3^j, the odd leg is m=3^(k−j) and the primitive other sides are b₀=(m²−1)/2, c₀=(m²+1)/2. Normalize the Gaussian rotation to

    U_m = (−b₀+i m)/c₀ = (1+i m)/(1−i m).

It is a norm-one unit modulo 3^(k+1), with v₃(U_m−1)=k−j. Cubing raises this valuation by exactly one: for z divisible by 3, the three terms in (1+z)^3−1 have a unique least-valuation term 3z. Hence U_m has order 3^(j+1). The norm-one units congruent to 1 modulo 3 have size 3^k, by the inverse Cayley parameter (u−1)/(i(u+1)), which is a conjugation-fixed multiple of 3. The m=3 rotation generates that group. This gives an actual table isomorphism with the inverse clock once the two generators are matched; the three leg-27 triples select three different subgroups in it:

| Triple with leg 27 | Reduced rotation mod 81 | Order |
| --- | --- | ---: |
| (27,364,365) | (−364+27i)/365 | 3 |
| (27,120,123) | (−40+9i)/41 | 9 |
| (27,36,45) | (−4+3i)/5 | 27 |

The literal link to the integer orbit is that 364, the even leg of the primitive triple, is reached at ordinary tick 17 from 27 (the replay's orbit supplies that entry). This is an observed encounter, not a general orbit mechanism. Those are the C₃, C₉ and C₂₇ orders, realized by taking the associated step on its own subgroup, not by claiming C₃ sits as a subgraph of the unchorded C₂₇. A hypotenuse of 27, in contrast, gives no nondegenerate integral triple: reduction modulo 3 would force both legs divisible by 3, and division repeats until the hypotenuse is 1.

## 3. An elliptic difference table is cyclic here, but cannot give Paley

For an independent explicit elliptic realization define θ³=θ−1 over F₃. The curve

    y²=x³+x²−(1+θ+θ²)x+(θ−θ²)

has 27 rational points, and P=(−θ,1+θ+θ²) generates them. The replay verifies nonsingularity, counts the points, and checks the complete table [i]P+[j]P=[i+j mod 27]P. Thus the clock and the Moore cycle transport along [j]P. This is a group/table statement, not an identification of the underlying algebraic curves or fields.

Index a binary matrix by group elements. Keep only differences ±P for the cycle, or pick one element from each {D,−D}, D≠0, and put A(x,y)=1 just when y−x is chosen. This produces any cyclic Cayley tournament on this difference table; over the integers A+Aᵀ=J−I. The signed matrix S=A−Aᵀ records the choice, and multiplication of circulant matrices represents convolution of functions on the same table. This is where the binary matrix, tournament, multiplication, and elliptic addition are genuinely connected.

The Paley tournament on field-additive F₂₇ satisfies SSᵀ=27I−J, by the standard quadratic-character correlation (for two distinct offsets, change variable to their ratio, which omits just 1). **No** orientation choice in the cyclic table can satisfy that law. Here is a short order-27 proof, a special case of [the classical cyclic skew-difference-set restriction](https://www.maths.nuigalway.ie/~padraig/Docs/PadraigOCathainNonAffineHadamard.pdf#page=15). If a cyclic S did satisfy it, the nonzero Fourier eigenvalues λ_j would be ±√(−27). With ζ a primitive 27th root of unity, the Galois automorphism ζ→ζ^a sends λ_j to λ_aj and acts on √(−27) by the sign of a mod 3. For frequencies j=3^ν a, ν=0,1,2, the signs are therefore fixed up to one choice per ν. In the inverse Fourier coefficient at step 1, the unit sum on modulus 27 or 9 vanishes: for each a mod 3, the remaining digits sum a full geometric progression. Only modulus 3 survives, and its signed root sum has magnitude √3. The coefficient at a generator must consequently have magnitude √27·√3/27=1/3, contradicting its required value ±1. Paley's flat matrix comes from the additive table (Z/3)^3, not from relabeling this elliptic or Collatz clock.

This explains three legitimate 27s (a clock length, an odd-cycle order, an elliptic group order), one separate field-additive 27, and a forward trajectory that none of these equivalences explains. No claim about Collatz convergence in general or degree-57 Moore existence follows.

## Replay

```js
const v=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)],mod=x=>(x%3+3)%3,e=x=>x.reduce((s,z,i)=>s+mod(z)*3**i,0);
const add=(u,w,sign=1)=>e(v(u).map((s,i)=>s+sign*v(w)[i]));
function M(u,w){const a=v(u),b=v(w),c=Array(5).fill(0);
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=a[i]*b[j];
 for(let i=4;i>=3;i--){c[i-2]+=c[i];c[i-3]+=c[i];}return e(c.slice(0,3));}
const R=Array.from({length:27},(_,i)=>i), inv=x=>R.find(y=>M(x,y)===1),eq=(P,Q)=>String(P)===String(Q);
let pick;
for(const a of R)for(const b of R){
 const f=x=>add(add(add(M(M(x,x),x),M(x,x)),M(a,x)),b);
 if(!f(a))continue;
 const E=[null,...R.flatMap(x=>R.filter(y=>M(y,y)===f(x)).map(y=>[x,y]))];
 if(E.length!==27)continue;
 function plus(P,Q){
  if(!P)return Q;if(!Q)return P;const [x,y]=P,[z,w]=Q;
  if(x===z&&add(y,w)===0)return null;
  const s=x===z?M(add(M(2,x),a),inv(M(2,y))):M(add(w,y,-1),inv(add(z,x,-1)));
  const r=add(add(add(M(s,s),1,-1),x,-1),z,-1);
  return [r,add(M(s,add(x,r,-1)),y,-1)];
 }
 for(const P of E.slice(1)){
  let Q=null;const T=[];
  do{T.push(Q);Q=plus(Q,P);}while(Q&&T.length<28);
  if(T.length!==27)continue;
  for(let i=0;i<27;i++)for(let j=0;j<27;j++)if(!eq(plus(T[i],T[j]),T[(i+j)%27]))throw Error('group');
  pick={a,b,P,T};break;
 }
 if(pick)break;
}
if(!pick)throw Error('curve');
const step=x=>x%2?3*x+1:x/2;
const orbit=x=>{const t=[x];while(x!==1){x=step(x);t.push(x);}return t;};
const t=orbit(27), below=t.findIndex(x=>x<27),at=t.indexOf(Math.max(...t));
if(t.length!==112||Math.max(...t)!==9232||below!==96||at!==77||t[17]!==364)throw Error([below,at]);
const first=Array.from({length:27},(_,i)=>orbit(i+1));
const triples=[];for(let a=1;a<27;a++)if(729%a===0)triples.push([27,(729/a-a)/2,(729/a+a)/2]);
for(let m=1;m<=12;m++){
 const S=new Set();for(let x=0;x<2**m;x++){let n=27*x,b=0;for(let i=0;i<m;i++){b|=(n%2)<<i;n=n%2?(3*n+1)/2:n/2;}S.add(b);}
 if(S.size!==2**m)throw Error('parity');
}
let walks=0;const pow=[];let a=1;for(let i=0;i<54;i++){pow.push(a);a=2*a%81;}
if(a!==1||new Set(pow).size!==54)throw Error('clock');
for(let y=1;y<81;y++)if(y%3)for(let r=0;r<27;r++){
 const A=pow.filter(p=>p*y%81===1+3*r);if(A.length!==1)throw Error('clock');walks++;
}
console.log({orbit27:{steps:t.length-1,peak:t[at],timePeak:at,below,odd:t.filter(x=>x%2).length-1,previousMaxSteps:Math.max(...first.slice(0,26).map(x=>x.length-1))},triples,walks,curve:pick});
function gcd(a,b){return b?gcd(b,a%b):a;}
const mr=(x,m)=>(x%m+m)%m;
function rp(a,b,m){return [mr(a[0]*b[0]-a[1]*b[1],m),mr(a[0]*b[1]+a[1]*b[0],m)];}
let rotRows=[];
for(let k=1;k<=6;k++)for(let j=0;j<k;j++){
 const n=3**(k-j),modu=3**(k+1),c=(n*n+1)/2,b=(n*n-1)/2;
 const s=Array.from({length:modu},(_,i)=>i).find(i=>mr(i*c,modu)===1);
 const u=[mr(-b*s,modu),mr(n*s,modu)];let z=[1,0],d=0;
 do{z=rp(z,u,modu);d++;if(d>modu)throw Error('order');}while(String(z)!=='1,0');
 if(d!==3**(j+1)||gcd(n,b)!==1)throw Error('rotation');
 if(k===3)rotRows.push([3**j,n,b,c,d]);
}
const square=new Set(R.slice(1).map(x=>M(x,x))),chi=x=>x?(square.has(x)?1:-1):0;
for(const x of R)for(const y of R){
 const a=R.reduce((s,z)=>s+chi(add(z,x,-1))*chi(add(z,y,-1)),0);
 if(a!==27*Number(x===y)-1)throw Error('Paley Gram');
}
const possible=new Set();
for(let b=0;b<8;b++){
 let re=0,im=0;
 for(let j=1;j<27;j++){
  let u=j,k=0;while(u%3===0){u/=3;k++;}
  const sg=(u%3===1?1:-1)*(b>>k&1?1:-1), t=2*Math.PI*j/27;
  re+=sg*Math.sqrt(27)*Math.sin(t)/27;im+=sg*Math.sqrt(27)*Math.cos(t)/27;
 }
 if(Math.abs(Math.abs(re)-1/3)>1e-12||Math.abs(im)>1e-12)throw Error('inverse Fourier');
 possible.add(Math.sign(re));
}
console.log({rotRows,PaleyGram:729,generatorSigns:[...possible].map(x=>x/3)});

```
