# The entire bounded-shadow B=2 interval: exact invariant density, renewal address dimension, and typical rate

Builds on [September S14 bounded shadow source](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/agents/broadcast/MSG-3117-from-opus-2026-09-27-opus-s14-collatz-shadow-flp-2.md) and [countable j>=4 Cantor subsystem](https://github.com/eliottcassidy2000/each-problem/commit/66b4944a6cf5455a72c35f03940054543c18816d). We include the incomplete j=3 branch rather than restricting it away. This solves the real symbolic return dynamics and the Hausdorff dimension of its 2-adic addresses, not physical positive-integer existence.

## 1. Entire real carrier

In x=η−1 on [0,1), f(x)=3x/2 for x<2/3, and f(x)=(3x−2)/4 for x>=2/3. On J=[a,1), a=2/3, first return after a v=2 step and j subsequent v=1 steps has inverse F_j(y)=a+r_j y, r_j=(4/3)(2/3)^j. For j>=4 the image intervals F_j(J) are full branches; j=3 is an upper partial branch with image [a,27/32). They partition J except lower endpoint a (which maps to0), ordered by j decreasing. Every x>0 outside J enters it in finitely many steps, unless a forward iterate is0, in which case the all-v1 tail remains0. On every infinite-return itinerary the inverse multiplication on one return is <=32/81<1, and on a partial return is <=4/3. Hence the Bernstein remainder tends to zero, also in an eventually-all-v1 itinerary. The entire real B=2 bounded-shadow interval is self-consistent, with the incomplete branch not merely a Cantor subsystem. It is still not a guarantee of any positive integer orbit.

## 2. Exact invariant density from a single boundary return orbit

Write R for the induced return map. Define z_0=1 (left limit), z_{n+1}=R(z_n^-) and weights w_0=1, w_{n+1}=r_{j_n} w_n, where j_n is the gap of z_n's left branch. The orbit is dyadic: z_1=27/32, z_2=1377/2048, gaps start 3,4,13,5,3,10,3,7,3,9,7,4. All other branch endpoints have a nontrivial power of3 in the denominator (and cannot be dyadic), so this is an unambiguous exact rational recurrence. Since z_n=a+r_{j_n}z_{n+1},

w_n z_n = a w_n + w_{n+1}z_{n+1}, hence Σ_{n>=0}w_n=1/a=3/2.

For a truncation interval I_z=[a,z), all branches j>j(z) are fully contained, and the top branch gives a truncated image [a,R(z^-)). The sum of inverse slopes from the full contained branches is Σ_{j>j(z)}r_j=2 r_{j(z)}. Thus the transfer operator obeys
L 1_{I_z}=2 r_{j(z)} 1_J + r_{j(z)} 1_{I_{R(z^-)}}.
It follows directly that
h(y)=C Σ_{n>=0} w_n 1_{[a,z_n)}(y),  C=(Σ w_n(z_n-a))^{-1}
is invariant: the constant term after applying L is 2Σ_{n>=1}w_n=1, and the remaining series shifts exactly. This positive decreasing density lies between C and3C/2. The series converges geometrically at rate <=32/81.

Ergodicity proof, without assuming independence of the return gaps: every finite return cylinder is an interval mapped affinely onto an initial interval [a,z]. It shrinks at rate <=(32/81)^k. A whole branch contained in [a,z] occupies at least 2/9 of its length: use the next lower j branch, of length (1/3) r_{j+1}, and z-a<=r_j. If E is invariant and positive measure, choose a Lebesgue density point and its shrinking cylinders. The proportion of E in each tends to1. Their affine images have the same proportion, then a full branch inside each has proportion tending to1, and mapping it onto J proves E has full measure. Thus μ=h dy is ergodic and equivalent to Lebesgue, and unique among invariant absolutely continuous probabilities (by ergodicity and equivalence). The usual induced tower gives the invariant probability of the original f, since the return mean below is finite.

## 3. Exact return frequency and growth on almost every REAL shadow

Let τ=j+1 be the number of accelerated odd steps in a return; total halving valuation j+2=τ+1. With z in branch j, lower endpoint l_j=a+a r_j, the integrated return time on [a,z] is
(j+1)(z-l_j)+(2j+8)r_j/3,
from summing the geometric tail of full branches. The integral on all J is 172/81. Therefore the mean τbar is the ratio of two explicitly convergent series: Σw_n times that truncated integral over Σw_n(z_n-a). Tail errors after N terms <=(w_N/(1−32/81)) times respectively 172/81 and1/3. Exact rational N=100 calculation brackets
C≈2.47501505346878665, τbar≈6.66343533496041818.
The first several gap masses j=3,4,5 are approximately .17315199794,.21877973510,.20218684778. The density height is not constant. A.e. real itinerary has v=2 frequency 1/τbar≈.15007274022, mean valuation1+1/τbar, hence hypothetical physical divergent growth exponent in base2 per accelerated odd step log₂3−1−1/τbar≈.43488976050. This conditional statement concerns real-typical shadow itineraries, not typical physical positive integers.

The pushforward of μ to 2-adic odd addresses is exact-dimensional of dimension
d_typ=(τbar log₂3−τbar−1)/(τbar+1)≈.378141090812392.
Proof: a k-return cylinder has Lebesgue length product r_j times the length of the image initial interval. That image contains R^k(y), and μ has bounded density, hence by Borel–Cantelli its length is >=exp(−εk) eventually for μ-a.e. y and every ε>0. Birkhoff now gives −log₂ μ(cylinder)/k→τbar log₂3−τbar−1. The corresponding 2-adic address ball (including the next v=2 marker) has radius 2^{−A_k−3}, A_k=Σ(j+2). Its exponent/k→τbar+1; successive ratios tend1, so the same local dimension holds at intermediate dyadic scales. Finite-return cylinders are exactly these valuation cylinders because g_v(u)=(2^v u−1)/3 sends odd 2-adic u to odd x with valuation v. No claim of an integer in this set follows.

## 4. Full 2-adic address-set dimension via a renewal code

The upper partial branch is NOT a new arbitrary degree of freedom: its later truncations are forced by the one boundary orbit z_n. From initial interval [a,z_n), choosing any j>j_n is a full branch back to J. Choosing j=j_n advances to [a,z_{n+1}). Accordingly the entire admissible gap language is concatenations of the countable prefix-free return words
(j_0,j_1,...,j_{n−1},j),  n>=0, j>j_n,
with at most an eventual all-boundary suffix. Each reset word maps its interval onto J. In 2-adic addresses it gives a contracting similarity of ratio 2^{-(A_n+j+2)}, acting on the odd ball U={u≡1 mod8} whose next valuation is2, where A_n=Σ_{i<n}(j_i+2). Distinct reset words have disjoint 2-adic images of U: the first different gap decides a different valuation once the next v2 is read, and we retain that marker. So the full 2-adic address set is the countable disjoint similarity attractor with these reset words, up to countably many boundary suffixes and initial v1 prefixes. Its dimension d is unique solution
Σ_{n>=0} Σ_{j>j_n} 2^{-d(A_n+j+2)}=1,
or equivalently

**Σ_{n>=1}2^{-d A_n}=2^d−1.**

Standard direct proof: for s>d cover with cylinders of k reset words, whose s-sum tends0; for s<d select a sufficiently large finite subbank with s-sum>1, and use its strongly separated similarity measure. Initial finite v1 strings are countably many similarities and do not change dimension. Boundary-only tails are at most countably many; the fixed x=0 is a singleton. The full dimension is d≈0.3902699979691915, strictly higher than the j>=4-only subbank dimension (root 2^{-6d}/(1−2^{-d})=1, about .361991800696) and the real-typical address dimension .378141090812392. This is a countable full-reset language selected by the rational boundary orbit, not a finite-type assumption.

Certified root: writing t=2^{-d}, the equation is t−1+Σ_{n>=1}t^{A_n+1}=0. Since A_{n+1}−A_n>=5, after N terms the missing positive tail is <=t^{A_N+6}/(1−t^5). Exact 50-term rational evaluations at 762986799411668/10^15 and 762986799411669/10^15 give both lower/upper sign pairs (-,-) and (+,+), respectively. Hence root t lies strictly between those rationals. The initial A_n are [5,11,26,33,38,50,55,64,69,80,89,95,101,107,113,119], A_50=384. This is an exact dimension characterization and rational bracket, not a fit to finite prefix counts.

## 5. Exact replay for density and mean

```js
function calcShadow(N){
 const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b){let t=a%b;a=b;b=t}return a},rat=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);return [a/g,b/g]},add=(a,b)=>rat(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),div=(a,b)=>rat(a[0]*b[1],a[1]*b[0]),a=rat(2,3),r3=rat(32,81),one=rat(1);
 function step(z){let P=3n*z[0]-2n*z[1],Q=4n*z[1],j=0;if(P<=0n)throw Error("at endpoint");while(3n*P<=2n*Q){P*=3n;Q*=2n;j++}return {j,y:rat(P,Q),r:rat(2n**BigInt(j+2),3n**BigInt(j+1))}}
 let z=one,w=one,A=rat(0),B=rat(0),sumw=rat(0),hist={},first=[],prob=Array(10).fill(null).map(()=>rat(0));
 const lengths=Array.from({length:10},(_,j)=>{if(j<3)return [a,a];let r=rat(2n**BigInt(j+2),3n**BigInt(j+1));return [add(a,mul(r,a)),j===3?one:add(a,r)]}),cmp=(a,b)=>a[0]*b[1] < b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0;
 for(let n=0;n<N;n++){let {j,y,r}=step(z);if(j<3)throw Error("gap");sumw=add(sumw,w);A=add(A,mul(w,sub(z,a)));let l=add(a,mul(r,a)),part=sub(z,l);if(cmp(part,rat(0))<0)throw Error("neg");let integ=add(mul(rat(j+1),part),div(mul(rat(2*j+8),r),rat(3)));B=add(B,mul(w,integ));for(let j=3;j<10;j++){let [lo,hi]=lengths[j],top=cmp(z,hi)<0?z:hi,over=cmp(top,lo)>0?sub(top,lo):rat(0);prob[j]=add(prob[j],mul(w,over))}
 if(n<12)first.push({n,j,z:`${z[0]}/${z[1]}`,w:`${w[0]}/${w[1]}`});hist[j]=(hist[j]||0)+1;w=mul(w,r);z=y}
 let rem=div(w,sub(one,r3)),aErr=div(rem,rat(3)),bErr=mul(rem,rat(172,81));const E_low=div(B,add(A,aErr)),E_hi=div(add(B,bErr),A),C_low=div(one,add(A,aErr)),C_hi=div(one,A);
 const fmt=(x,d=20)=>{let s=10n**BigInt(d),v=x[0]*s/x[1];return `${v/s}.${(v%s).toString().padStart(d,"0")}`};let result={N,first,hist,A:fmt(A),B:fmt(B),massSum:fmt(sumw),remainder:fmt(rem),C:[fmt(C_low),fmt(C_hi)],E:[fmt(E_low),fmt(E_hi)],gapProb:prob.slice(3).map(q=>[fmt(div(q,add(A,aErr))),fmt(div(add(q,aErr),A))])};return result
}
console.log(calcShadow(100));
```
```json
{
  "N": 100,
  "first": [
    {
      "n": 0,
      "j": 3,
      "z": "1/1",
      "w": "1/1"
    },
    {
      "n": 1,
      "j": 4,
      "z": "27/32",
      "w": "32/81"
    },
    {
      "n": 2,
      "j": 13,
      "z": "1377/2048",
      "w": "2048/19683"
    },
    {
      "n": 3,
      "j": 5,
      "z": "55801305/67108864",
      "w": "67108864/94143178827"
    },
    {
      "n": 4,
      "j": 3,
      "z": "8064243441/8589934592",
      "w": "8589934592/68630377364883"
    },
    {
      "n": 5,
      "j": 10,
      "z": "189347250753/274877906944",
      "w": "274877906944/5559060566555523"
    },
    {
      "n": 6,
      "j": 3,
      "z": "1079766374869179/1125899906842624",
      "w": "1125899906842624/984770902183611232881"
    },
    {
      "n": 7,
      "j": 7,
      "z": "26662481394901803/36028797018963968",
      "w": "36028797018963968/79766443076872509863361"
    },
    {
      "n": 8,
      "j": 3,
      "z": "17342582271002333451/18446744073709551616",
      "w": "18446744073709551616/523347633027360537213511521"
    },
    {
      "n": 9,
      "j": 9,
      "z": "408624983970873222267/590295810358705651712",
      "w": "590295810358705651712/42391158275216203514294433201"
    },
    {
      "n": 10,
      "j": 7,
      "z": "891311807915286216349491/1208925819614629174706176",
      "w": "1208925819614629174706176/2503155504993241601315571986085849"
    },
    {
      "n": 11,
      "j": 4,
      "z": "560055236737804855304196627/618970019642690137449562112",
      "w": "618970019642690137449562112/16423203268260658146231467800709255289"
    }
  ],
  "hist": {
    "3": 22,
    "4": 21,
    "5": 16,
    "6": 13,
    "7": 15,
    "8": 5,
    "9": 2,
    "10": 1,
    "11": 1,
    "12": 1,
    "13": 3
  },
  "A": "0.40403794659692213357",
  "B": "2.69228073001878138786",
  "massSum": "1.49999999999999999999",
  "remainder": "0.00000000000000000000",
  "C": [
    "2.47501505346878665117",
    "2.47501505346878665117"
  ],
  "E": [
    "6.66343533496041817513",
    "6.66343533496041817513"
  ],
  "gapProb": [
    [
      "0.17315199793553531346",
      "0.17315199793553531346"
    ],
    [
      "0.21877973509955543861",
      "0.21877973509955543861"
    ],
    [
      "0.20218684778228858802",
      "0.20218684778228858802"
    ],
    [
      "0.13480387051004506463",
      "0.13480387051004506463"
    ],
    [
      "0.08986927088655381165",
      "0.08986927088655381165"
    ],
    [
      "0.05991285074482254920",
      "0.05991285074482254920"
    ],
    [
      "0.03994190058094999711",
      "0.03994190058094999711"
    ]
  ]
}
```

The archive's two-completion distinction is preserved: any countable subset of actual integer addresses has zero mass under the real-typical address measure; such a set could still be nonempty, and these dimension/ergodic results do not exclude a single positive divergent orbit. In particular HYP-9164 remains open.

## Certified renewal root replay and primary source distinction

As in the old S14, [Flatto–Lagarias–Pollington, Acta Arithmetica 70 (1995), 125–147](https://matwbn.icm.edu.pl/ksiazki/aa/aa70/aa7023.pdf) concern fractional parts with a fixed rational power p/q, not the adaptive halving itinerary. The present renewal system uses an exact boundary orbit with a variable return gap; neither its full real invariant density nor the address dimension invokes FLP as an integer exclusion.

```js
let zP=1n,zQ=1n,A=[],acc=0;const gcd=(a,b)=>b?gcd(b,a%b):a;for(let n=0;n<50;n++){let p=3n*zP-2n*zQ,q=4n*zQ,j=0;while(3n*p<=2n*q){p*=3n;q*=2n;j++}let g=gcd(p,q);zP=p/g;zQ=q/g;acc+=j+2;A.push(acc)}
function signBound(t,den,A){let max=A.at(-1)+1,S=0n;for(let a of A)S+=t**BigInt(a+1)*den**BigInt(max-a-1);let base=S+t*den**BigInt(max-1)-den**BigInt(max);let hiNum=base*(den**5n-t**5n)+t**BigInt(max+5);return [base<0n?-1:base>0n?1:0,hiNum<0n?-1:hiNum>0n?1:0]}
let den=10n**15n,low=0n,high=den;while(high-low>1n){let t=(low+high)/2n,[sign,upper]=signBound(t,den,A);if(upper<0)low=t;else if(sign>0)high=t;else throw Error('tail too wide')}
console.log(String(low),String(high),signBound(low,den,A),signBound(high,den,A));
```
