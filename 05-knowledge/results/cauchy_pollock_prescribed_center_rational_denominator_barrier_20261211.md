# At a prescribed Pollock center, small denominators cannot fill the signed rail

2026-12-11. **Proved.** Fix \(C>0\). At each positive integer center \(m\), among the integers \(|D|\le C m^{2/3}\), the entire signed first-escape chart with a rational coefficient \(k=p/q\) in lowest terms and \(q\le B\) produces only
\[
 O_{C,\epsilon}\!\left(m^{1/2+\epsilon}B+m^{1/3+\epsilon}\right)
\]
distinct \(D\), for every \(\epsilon>0\), uniformly for \(B\ge1\). No radius cap, CRT class, or restriction on the numerator is needed. In particular, even using **all integral coefficients** produces a vanishing fraction of the defect window at **every** prescribed center. Filling a fixed positive fraction of a bank interval of length \(\asymp m^{2/3}\) by this rational extension requires \(B\ge m^{1/6-o(1)}\) in the exponent sense: for each \(\delta>0\), \(B\le m^{1/6-\delta}\) cannot suffice for large \(m\). This is not an obstruction to other five-tetrahedron constructions or a resolution of [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

This complements [Heraclitus's exact local test](https://github.com/eliottcassidy2000/math/commit/ca2aeb7dc5c3fa72939e288980b691ac72fcb476) for one fixed \(k\), and the [cross-center abundance](https://github.com/eliottcassidy2000/math/commit/41093c29db18a1284e4cdfe84be27ae0edec6e37) of the same signed chart. The obstruction here is an absolute-height count: it persists if one is free to choose every numerator and ignore the old CRT filters.

## Eliminate the target rather than the center

The chart has \(h,n,j\in\mathbb Z\), \(n>|j|\), \(n\equiv j\bmod2\). For integer offsets it requires \(kh\) even; for the upper bound it suffices that \(kh\) is integral. Its two output equations are
\[
 D=F(h)+knj,\quad F(h)=40h^2+25h+5,\qquad
 W=m+D-1=n^2+j^2+(kh)^2+20h^2+9h .
\]
For integral offsets \(h+kh/2\pm(n-j)/2,\ h-kh/2\pm(n+j)/2,\ -1-4h\), expansion gives the five-tetrahedron identity \(5T(m)+mD/2\), with \(T(v)=(v^3-v)/6\). The count does not need positivity or distinctness of those terms. Swapping the two pair labels lets us assume \(p\ge0\) by changing the signs of \(k,j\) together.

For nonzero \(h\), integrality implies \(h=qt,\ kh=pt\), \(t\in\mathbb Z\setminus\{0\}\). Since \(20h^2+9h\ge 10h^2\) for integral \(h\), the absolute height constraint is automatic:
\[
 |n|,\ |j|,\ |h|,\ |pt|\ll_C\sqrt m .
\]
Thus for each denominator there are \(O_C(\sqrt m\log(2m))\) possible pairs \((p,t)\) with \(p>0\): for fixed \(1\le |t|\ll\sqrt m\), sum the bound \(O(\sqrt m/|t|)\) for \(p\). Eliminating \(D\) now fixes the binary norm target:
\[
 M_0=m-(pt)^2+20h^2+16h+4=n^2+j^2-(p/q)nj ,
\]
\[
 U^2-\Delta j^2=4q^2M_0,\qquad U=2qn-pj,\quad\Delta=p^2-4q^2 .
\]

## Uniform nonzero fibers

Suppose first \(\Delta\ne0,\ M_0\ne0\). If \(\Delta>0\) is a square, integer factorization bounds the solutions by \(O(\tau(|4q^2 M_0|))\). Otherwise send the solution to \(U+j\sqrt{\Delta}\) in the maximal order of its quadratic field. Its principal ideal has prescribed positive absolute norm. The split/inert/ramified factorization gives at most \(\tau(|4q^2M_0|)\) possible ideals, uniformly in the field: at a split prime \(r^e\) there are at most \(e+1\) exponent assignments, and at other primes at most one. See [Conrad, quadratic ideal factorization](https://kconrad.math.uconn.edu/blurbs/gradnumthy/quadraticgrad.pdf#page=20).

For each ideal the generators differ by units. Imaginary quadratic fields have at most six units. In the real case both embeddings of a solution are \(O_C(m)\), since \(p,q\ll_C\sqrt m\), and are bounded below in absolute value by \(\gg_C m^{-1}\) because their product is a nonzero integer. Distinct unit absolute values larger than one are separated multiplicatively by at least the golden ratio: for a positive leading unit \(v>1\), the trace \(v\pm v^{-1}\) is an integer, so either \(v-v^{-1}\ge1\) or \(v+v^{-1}\ge3\). This also bounds ratios of two distinct absolute values, and each value has at most two signs. Thus \(O_C(\log(2m))\) generators per ideal suffice uniformly. The norm size is \(O_C(m^2)\), so the divisor bound yields \(O_{C,\epsilon}(m^\epsilon)\) solutions per \((p,q,t)\), absorbing both logarithms into \(\epsilon\). This proves the first term of the asserted bound.

## Singular and zero rails

* If \(\Delta\) is nonsquare and \(M_0=0\), the norm equation forces \(n=j=0\), outside the chart.
* If \(\Delta=a^2>0\) and \(M_0=0\), subtract \(4h^2\) from the equality \((pt)^2=m+20h^2+16h+4\). This gives
  \[
   (a|t|-4h-2)(a|t|+4h+2)=m .
  \]
  Both factors are positive since their product is positive and their sum is \(2a|t|>0\). Each factor pair determines \(h,a|t|\), thus also \(|pt|\) and \(k=|pt|/|h|\). There are \(O_\epsilon(m^\epsilon)\) profiles. Each remaining \((n,j)\) lies on one of two rational lines through zero and \(D=F(h)+n^2+j^2\). Along either primitive integer ray the norm is a fixed positive integer times a square, so an interval of length \(O_C(m^{2/3})\) holds at most \(O_C(m^{1/3}+1)\) outputs, even if it starts at zero.
* The discriminant-zero coefficient is \(k=2\). Now \((n-j)^2=m+(4h+2)^2\), so the same divisor factorization with \(n-j\) in place of \(a|t|\) gives \(O_\epsilon(m^\epsilon)\) feasible \(h\). For each such \(h\), \((n+j)^2=m+2D-64h^2-34h-6\) again gives \(O_C(m^{1/3}+1)\) possible \(D\).
* For \(k=0\) there are only \(O_C(m^{1/3}+1)\) values \(F(h)\) in the window. For \(h=0,k\ne0\), \(W=n^2+j^2\) implies \(n\asymp_C\sqrt m\) for large \(m\), and \(|j|\ll_C Bm^{1/6}\) since \(k\ge1/B\). We may assume \(B\le m^{1/6}\), as the claimed estimate is already trivial otherwise. Then \(j^2\ll_C m^{2/3}\) and \(n^2=m+O_C(m^{2/3})\). There are \(O_C(m^{1/6}+1)\) possible \(n\) and \(O_C(Bm^{1/6}+1)\) possible \(j\); each pair fixes \(D\) directly by \(W\). This is smaller than the main bound.

These exceptional cases explain why simply invoking a uniform Pell estimate without separately treating zero and split norms would not establish the denominator barrier.

## A marked tournament read and three archive transfers

Sort the five offsets to get the transitive order and mark each edge by the sum of its two offsets. Keep the ordered, disjoint pair edges. Their marks \(e_1,e_2\) give \(e_1+e_2=4h\) and \(e_1-e_2=2kh\); for \(h\ne0\) the reduced denominator of \(2(e_1-e_2)/(e_1+e_2)\) is exactly \(q\). Swapping the pair edges changes the sign but not the denominator. The ordinary A000568 class, which is transitive throughout, discards this observable. The counted obstruction belongs to an explicitly marked two-edge chart, not the unmarked metagraph.

* [July quadratic compositum bridge](https://github.com/eliottcassidy2000/math/commit/cff7daa5fff813c76d3312aed0a9b69055bc41c9) retained the one quadratic object after combining two originally distinct reads. Here eliminating \(D\) leaves a quadratic norm even though the field can vary with the rational slope; the uniform unit-spacing step is what lets us sum across fields.
* [October Collatz admissible-denominator budget](https://github.com/eliottcassidy2000/math/commit/75e6ea086ec33b48dfeac012c83c01bc49b3097c) isolates a reduced denominator before testing whether a given physical height is possible. The exact relation here is \(h=qt,\ kh=pt\); it comes from integrality, not any irrationality estimate or claim about Collatz.
* [November marked half-cut fold](https://github.com/eliottcassidy2000/math/commit/bfbe5f4d5a6e104322d77ae991d9f6a9605a51aa) keeps nongeneric cut contributions separate instead of assuming all projected states are transversal. Here the split-zero and discriminant-zero fibers are the actual exceptional states; factoring \(m\), not the zero norm, controls them.

The next credible selector within this chart must use genuinely large reduced denominators with the actual divisibility \(q\mid nj\), or leave this marked rail. Clearing a finite list of local gates does not change the fixed-center density bound for small denominators.

## Exact finite checks

The replay audits the identities, exceptional-profile divisor factorizations, marked read and cubic witness identity. It uses bounded integer fixtures for norms, BigInt for the defect cutoff and the cubic identity, and separately includes rational split-zero examples in the height window.

```js
const assert=(v,t)=>{if(!v)throw Error(t)},gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const poly=h=>40*h*h+25*h+5, square=x=>x>=0&&Math.floor(Math.sqrt(x))**2===x;
let hit=0,nonzero=0,split=0,singular=0,kTwo=0,hZero=0,kZero=0;
function audit(p,q,h,n,j){
 assert(gcd(p,q)===1&&q>=1&&n>Math.abs(j),'input');
 const b=p*h/q; if(!Number.isInteger(b)||b%2||(n-j)%2||(p*n*j)%q)return;
 const D=poly(h)+p*n*j/q,W=n*n+j*j+b*b+20*h*h+9*h,m=W-D+1;
 if(m<1||BigInt(Math.abs(D))**3n>8n*BigInt(m)**2n)return;
 const f1=2*h+b,f2=2*h-b;
 if(h!==0){assert(Math.abs(f1+f2)/gcd(2*(f1-f2),f1+f2)===q,'edge denominator');}
 const E=p*p-4*q*q,C=m-b*b+20*h*h+16*h+4,u=2*q*n-p*j;
 assert(u*u-E*j*j===4*q*q*C,'norm split');
 assert(n*n+j*j+b*b+10*h*h<=W,'automatic box');
 const x=(n-j)/2,y=(n+j)/2,a=b/2;
 const rs=[h+a-x,h+a+x,h-a-y,h-a+y,-1-4*h].map(BigInt);
 const T=t=>(t*t*t-t)/6n, M=BigInt(m);
 assert(rs.reduce((s,v)=>s+v,0n)===-1n,'sum of offsets');
 assert(rs.reduce((s,v)=>s+T(M+v),0n)===5n*T(M)+M*BigInt(D)/2n,'cubic identity');
 if(M*BigInt(D)%2n!==0n)throw Error('integral parity');
 hit++;
 if(h===0)hZero++;
 if(p===0)kZero++;
 if(E===0){
   assert((n-j-4*h-2)*(n-j+4*h+2)===m,'double root gate');
   assert((n+j)**2===m+2*D-64*h*h-34*h-6,'double root count');
   kTwo++;
 }else if(C===0){
   assert(E>0&&square(E)&&p!==0&&h!==0,'only split zero');
   const a=Math.sqrt(E), t=h/q;
   assert((a*t-4*h-2)*(a*t+4*h+2)===m,'split zero divisor');
   assert(D===poly(h)+n*n+j*j,'split zero ray');
   singular++;
 }else{
   nonzero++;
   if(E>0&&square(E)){const a=Math.sqrt(E);assert((u-a*j)*(u+a*j)===4*q*q*C,'split nonzero');split++}
 }
}
for(let p=0;p<=28;p++)for(let q=1;q<=8;q++)if(gcd(p,q)===1)
 for(let t=-6;t<=6;t++)for(let n=1;n<=38;n++)for(let j=1-n;j<n;j++)audit(p,q,q*t,n,j);
for(let r=4;r<=420;r++)for(const t of [-2,2])for(const j of [2,4,6])audit(r*r+1,r,r*t,r*j,j);
assert([hit,nonzero,split,singular,kTwo,hZero,kZero].every(x=>x>0),'all main strata represented');
console.log({hit,nonzero,split,singular,kTwo,hZero,kZero});
```
