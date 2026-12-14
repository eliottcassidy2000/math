# Rule 90: three compatible but different characteristic-zero readings

2026-12-14. Start with the atlas's [four-zero carry chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md), [odd-route versus Lucas provenance](https://github.com/eliottcassidy2000/abstract-structures/blob/2122a8cc14d04b43e80eff853828f8f268e8645b/abstract-concepts/gilbreath-odd-route-basis-lucas-provenance.md), and [ordered prime comparison](https://github.com/eliottcassidy2000/math/commit/1612d4d845f9293f51aba11befd50cae6551d0ab). Use the tilted chart L=1+S with spatial shift S; mod 2 this is the ordinary Rule 90 light cone after shearing. The three following statements identify **which** integral datum travels beside that binary shadow. They do not prove Gilbreath, Chan–Pak, or existence of a shtuka over Spec Z.

## 1. Prime half-gaps: count the exact carry atlas at every precision

Let a_t be the integer difference row, and m_t(j)=min(a_t(j),a_t(j+1)). The atlas identity is a_(t+1)=L a_t−2m_t. For a depth-n apex, its top endpoint coefficients are binom(n,j) and a named injected source m_t(j) has coefficient −2 binom(n−1−t,j). Set n=2^s. At precision modulo 2^k the top tap set is exactly the two endpoints plus those internal j with v_2(j)≥s−k+1. This follows from binom(2^s,j)=(2^s/j)binom(2^s−1,j−1), with the last factor odd. Equivalently, for s≥k−1 the linear top operator is (1+S^(2^(s−k+1)))^(2^(k−1)) modulo 2^k: the mod-2 Frobenius identity lifts by taking repeated squares. Only the top operator has that coarse spacing; declaring the whole absolute-difference block decimated would discard the sources.

For the source at (t,j), write q=n−1−t and l=q−j. The valuation of its coefficient is 1 plus the number of binary carries in j+l: from the factorial identity v_2(q!)=q−popcount(q), each carry reduces the digit sum of the summands by one in total. Sum over all pairs j,l with j+l<2^s. Start at carry zero and end at zero. A bit pair has three choices if the entering/exiting carry are both zero or both one, and one choice for either switch. Weight each exiting carry one by z. The exact generating polynomial for source valuations minus one is
```
P_s(z) = ( [ [3,z],[1,3z] ]^s )_(0,0).
```
The source support at precision k is the sum of coefficients through z^(k−2); precision one has no sources. A source with j carries needs only its lowest k−1−j bits. This is exact for the additive source representation; for an independently supplied source stream every indicated coefficient is indispensable. We do not claim those minima are independent or that they can be evolved from their truncated values alone.

For j≥1 the coefficient of z^j is
```
sum over r≥1 of binom(j−1,r−1) binom(s−j,r) 3^(s−2r).
```
Here r is the number of runs of outgoing carry one. Their lengths compose j into r positive parts, and separators distribute the zero bits, the last of which is mandatory. Each run costs two switches with weight one rather than three. Constant coefficient is 3^s. For example precision 2 visits exactly 3^s sources; precision 3 visits 3^s+(s−1)3^(s−2) for s≥2. At any fixed k≥2 the support is 3^s times an explicit polynomial in s of degree k−2 (for s sufficiently large); its leading coefficient after division by 3^s is 1/(9^(k−2)(k−2)!). Thus the binary Sierpiński exponent log_2 3 survives **every fixed higher precision**, while the full triangle has order 4^s sources. The arithmetic of the actual prime tape enters the retained minima, not the support count.

There is an exact continuous growth interpolation. Let the allowed carry count be floor(theta s), for 0≤theta≤1, and let A_s count allowed sources. Define lambda(z)=(3(1+z)+sqrt(9(1−z)^2+4z))/2. Then
```
lim (log A_s)/s = inf_(0<z≤1) {log lambda(z) − theta log z}.
```
For the upper bound compare A_s z^floor(theta s) with P_s(z). For the lower bound, normalize the positive two-state matrix by a positive Perron vector to a Markov transition. Path probability, conditional on starting and ending at zero, is proportional to its original weight times z^j. The endpoint probability tends to its positive stationary value. The typical fraction of carries is rho(z)=z lambda'(z)/lambda(z), either by differentiating the Perron equation or by computing the stationary average of the marked transition. The law of large numbers holds also conditional on the final zero since it has probability bounded away from zero. Here rho(z) is continuous nondecreasing (differentiate log P_s in log z to get a nonnegative variance, then take the convex Perron limit), with limit zero at z=0 and rho(1)=1/2. Tilt at any typical fraction strictly below theta and let it approach theta. Contributions from a small band around that fraction give the reverse exponential bound by undoing z^j. At theta=0 use A_s=3^s; for theta≥1/2 take the limit of the tilts as z tends to 1. The pressure is just a calculation on the two-state carry graph, not a statistical assumption about primes.

## 2. Tournaments: Rule 90 on correlation, separate exact integer lift

(Chan–Pak pass, from the [THM-5126 tail law as used in the dyadic-neighborhood archive](https://github.com/eliottcassidy2000/math/blob/e22bd06edb570e7df73967e1f2344a12f342f94a/05-knowledge/results/dyadic_cones_two_block_20261111/README.md).) Use the transitive spine 0→...→n−1, apex with out-neighbors O on the spine, and one tail vertex beaten by the spine and beating the apex. Put M=sum_(i∈O)2^(n−1−i). For a pair i<j of out-neighbors the tail law subtracts 2^(j−i−1)+1[j=i+1]. Indeed in the reverse split every interior vertex independently chooses either of the two paths; the forward split is possible only if the two vertices are adjacent. The single-vertex response is 2^(n−1−i), because every later vertex may go on either path and every earlier one is forced to the first. Thus with C_d the number of pairs of marks at distance d,
```
H=1+2M−2C_1−sum_(d≥2) 2^(d−1) C_d.
```
If the last spine site is unmarked then M is even and (H−1)/2≡C_1+C_2 mod 2. For the finite mark polynomial A(X), the coefficients C_d are the corresponding Laurent coefficients of A(X)A(X^−1). Evolve A by multiplication by (1+X)^t in characteristic two and give the spine a fresh unmarked right margin. Then its correlation polynomial evolves by multiplication by (X+X^−1)^t, exactly the ordinary Rule 90 update. At times 2^u the correlation tape is the XOR of the two shifts ±2^u. This is a marked bit in an actual path count, not a formula for its higher digits.

Those higher digits can be lifted separately. Every odd residue mod 2^k is attained, by a nested one-apex family with O(k²) vertices. To raise precision from k−1 to k, prepend a blank block of length 2k+1. Either keep it blank or mark its sites 0 and k. The old contribution to the count is unchanged (old distances and right-end distances unchanged). Each new mark is far enough from the right end that its contribution to 2M vanishes mod 2^k, and every cross distance to an old mark is ≥k+1. The new pair toggles exactly 2^(k−1) mod 2^k. Induct starting with an unmarked spine of length one. This realizes a compatible sequence of residues for any odd 2-adic integer, with the older induced tournaments intact. It does not realize a prescribed ordinary positive integer as an exact count: the uncontrolled high bits matter for Chan–Pak.

### Recover the entire correlation tape from one run of second path-count bits

Write the symmetric Laurent correlation polynomial uniquely as f(Y) over F_2, where Y=X+X^−1, and let d bound its degree in Y. The basis Y^j is triangular in its largest positive Laurent exponent. Put L_2=[X^1]+[X^2]. With the padded spine, the time-t bit equals L_2(Y^t f(Y)). Lucas gives L_2(Y^v)=1 precisely at v=1 and v=2^j−2,2^j−1 for j≥2: odd exponents use [X^1] binom(2u−1,u), odd exactly when u is a power of two, while the even case for [X^2] reduces to the odd case by Frobenius. Choose D=2^j−2 with D/2>d+1. In [D−d,D+d] the only nonzero landmarks are D,D+1. Therefore reading the consecutive times D−d,...,D gives f_i+f_(i+1) at time D−i. Starting with f_(d+1)=0 reconstructs f. Fewer than d+1 linear binary readings cannot separate all symmetric polynomials of degree ≤d; this lower bound is on the ambient polynomial space, not on physical correlation tapes alone.

Normalize a nonzero mark word by removing empty margins, so its A is monic with constant term 1. Equality of the entire readout is then equivalent to equality of AA*, with A* its reciprocal. In the unique factorization over F_2, self-reciprocal factors have their multiplicity in A fixed. For a reciprocal pair with total multiplicity e, choose how to split e freely between the two sides, contributing e+1 choices. The physical normalized fiber has product(e+1) elements; reflection swaps all splits, with one fixed element iff all e are even. Thus the marked tournament observable loses exactly these factor splittings, even after the complete time trace.

The integer cost is separately a small transducer. In binary notation let J(V)=sum_(i<j in O) (2^(j−i−1)+1[j=i+1]) for the 1 bits of V. Appending a low bit b gives
```
(V,J,p) -> (2V+b, J+b(V+p), b), p=V mod 2.
```
Old distances do not change, and the new bit pairs with the old digits in their exact place weights, with the adjacent correction p. This recovers the full H=1+2V−J rather than just the Laurent correlation residue, without pretending to settle exact integer count coverage.

### Continuous count and discrete residue decorrelate in random marked spines

Fix k≥2 and choose the spine marks as independent fair bits. Partition the spine into disjoint windows of length 3k+2 away from the rightmost k sites, with an equal supply of distance types 2,...,k. At each window allow two sites at its designated distance, each with at least k blank sites to the corresponding outside boundary. Call the window good if all other marks there are zero and the two designated bits agree. Good windows are independent with probability p=2^(−3k−1). Condition on which windows are good and on all other information except the 00/11 choice in each good window. The latter choices are still independent and fair. Every good pair toggles only its designated bit modulo 2^k by the same distance calculation as above. If every distance has a good window, H is therefore uniform among odd residues. With J windows per distance, total variation from uniform is at most (k−1)(1−p)^J.

The actual count normalized by 2^n has a separate continuous limit. Write a_i for the digits of V from low to high, and put rho(V)=sum_i a_i 2^(−i−1) (the reversed binary fraction). Then the pair cost is sum_(i:a_i=1) floor(V/2^(i+1)) plus the number of adjacent 11s, so |J−V rho|≤n. Thus H/2^n=(V/2^n)(2−rho)+O(n/2^n). The fractions V/2^n and rho have independent uniform [0,1] limits, since any fixed number of leading and trailing bits are disjoint. The limiting normalized count is the product of independent uniform variables on [0,1] and [1,2], with density log 2 on (0,1) and log(2/z) on (1,2). Moreover the window proof can reserve those same leading and trailing blocks completely, as they leave arbitrarily many middle windows. So the continuous normalized limit and each fixed odd residue modulus 2^k are asymptotically independent. This is for the chosen one-apex random family; it is not pointwise coverage of the spectrum.

## 3. Integral Frobenius gluing: carry the marked mode

(Absolute-shtuka pass, compare the atlas's [Newton determinant baseline](https://github.com/eliottcassidy2000/math/commit/85e6a75bae20cc66c92c557aa67f253d0acc2dcb) and [ordered-prime hexagon](https://github.com/eliottcassidy2000/math/commit/1612d4d845f9293f51aba11befd50cae6551d0ab).) Let R=Z[x]/(x^n−1) and F_a=1+x+...+x^(a−1). If gcd(ab,n)=1, then C_(a,b)=F_a(x)^b/F_a(x^b) exists integrally in R. Each F_a on either argument has determinant a, by permuting all nontrivial n-th roots in (1−x^a)/(1−x). At any prime dividing a, n is a unit and the idempotent e=(1+...+x^(n−1))/n splits the constant mode. The F_a factors are units off it, since x^a−1 and x^n−1 have only root 1 in common and the off-constant factor excludes 1. The comparison on the constant mode is a^(b−1). At all other primes the denominator is a unit on all of R. Therefore the rational comparison is integral everywhere, with cyclic cokernel Z/a^(b−1). The identities
```
C_(a,bc)(x)=C_(a,b)(x)^c C_(a,c)(x^b)
C_(ab,c)(x)=C_(a,c)(x) C_(b,c)(x^a)
```
are exact, the second using F_(ab)=F_a(x)F_b(x^a). If b=p is prime and p∤a then C≡1 mod p by Frobenius. At a=b=p the reduction is 1−e mod p: the off-constant comparison stays 1 while the marked mode loses determinant p^(p−1). In particular on odd cyclic length the Rule 90 block (1+x)^(2^s) and its coarse Frobenius lift 1+x^(2^s) differ by exactly the marked cyclic Smith defect of order 2^(2^s−1).

Even cyclic length has a precise different behavior. Write g=2^v, v=v_2(n)≥1, m=2^s with s≥1. If s<v, a primitive 2^(s+1)-th root is a zero of (1+x^m) but not of (1+x)^m: no comparison even over Q. If s≥v, let h=n/g (odd). The inverse of 1+x^m is (1/2)sum_(i=0)^(h−1)(−x^m)^i. Multiplying the numerator by that signed sum is even because Frobenius gives (1+x)^m≡1+x^m mod 2 and the signed sum multiplies it to 2. Thus the comparison is integral. Its integer cokernel has rank one, with torsion order n^(m−1)/2^(g−1). Indeed the nonzero eigenvalue product of (1+x)^m is n^m in absolute value, from the derivative of x^n−1 at −1; the determinant of 1+x^m is 2^g, with value 2 on the missing −1 mode. The integral null line on each side of the comparison is spanned by (1,−1,...,−1). The adjugate has form c ww^T, whose entry gcd is |c| and whose trace is n c, equal to the nonzero eigenvalue product of the comparison (with its sign). The maximal-minor gcd is therefore the stated torsion order. Odd cycle length is not a cosmetic choice: the constant-mode loss is the whole odd-period story, but even cycles can contribute a genuine missing mode or obstruct gluing outright. These are finite comparison objects, not an arithmetic surface or a positivity theorem.

## Replays

The fold replay checks 175,994 instances including the carry support count and direct integer-source identity. The independent tournament replay counts 510 explicit small tournaments and lifts all 512 odd residues mod 1024.
```js
function add(x,y){let L=Math.max(x.length,y.length);return Array.from({length:L},(_,j)=>(x[j]||0n)+(y[j]||0n))}
function p(s){let a=[1n],b=[0n];for(let i=0;i<s;i++)[a,b]=[add(a.map(x=>3n*x),b),[0n,...add(a,b.map(x=>3n*x))]];return a}
function cnt(a,b){let c=0,n=0;while(a||b||c){c=((a&1)+(b&1)+c)>>1;n+=c;a>>=1;b>>=1;}return n;}
let checks=0;for(let s=0;s<=9;s++){const q=Array(s+1).fill(0n),N=1<<s;for(let j=0;j<N;j++)for(let l=0;j+l<N;l++){q[cnt(j,l)]++;checks++;}if(q.some((v,i)=>v!==(p(s)[i]||0n)))throw Error("carry");}
let seed=37;function rng(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>7)%n;}
function pas(x){let y=[1n];for(let q=1;q<=x;q++){y.push(1n);for(let j=q-1;j>0;j--)y[j]+=y[j-1];}return y}
for(let s=1;s<=6;s++){const n=1<<s,P=Array.from({length:n+1},(_,i)=>pas(i));for(let trial=0;trial<12;trial++){
 const a=Array.from({length:n+1},()=>BigInt(rng(528))),p0=P[n].reduce((z,c,j)=>z+c*a[j],0n);
 let row=a;let exact=p0;
 for(let t=0;t<n;t++){
  const Q=P[n-1-t];const next=row.slice(1).map((v,j)=>{const w=row[j];exact-=2n*Q[j]*(v<w?v:w);return v<w?w-v:v-w;});row=next;
 }
 if(exact!==row[0])throw Error("signed");
 for(let k=1;k<=10;k++){
  const mod=1n<<BigInt(k), select=P[n].reduce((z,c,j)=>c%mod?z+c*a[j]:z,0n);let w=a,tot=select;
  for(let t=0;t<n;t++){const Q=P[n-1-t];w=w.slice(1).map((v,j)=>{const u=w[j];if(cnt(j,n-1-t-j)<=k-2)tot-=2n*Q[j]*(v<u?v:u);return v<u?u-v:v-u;});}
  if((tot-row[0])%mod!==0n)throw Error("sparse ledger");checks++;
 }
}}
console.log(checks);
```
```js
function H(n,O){
 const adj=Array.from({length:n+2},()=>[]);
 const root=n+1,tail=n;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)adj[i].push(j);
 for(let i=0;i<n;i++){adj[i].push(tail);if(O.includes(i))adj[root].push(i);else adj[i].push(root);}
 adj[tail].push(root);
 let bin=new Map;for(let i=0;i<n+2;i++)bin.set((1<<i)*(n+2)+i,1);
 for(let k=1;k<n+2;k++){let z=new Map;for(const [s,num] of bin){const m=Math.floor(s/(n+2)),i=s%(n+2);for(const j of adj[i])if(!(m&(1<<j))){const id=(m|(1<<j))*(n+2)+j;z.set(id,(z.get(id)||0)+num);}}bin=z;}return [...bin.values()].reduce((a,b)=>a+b,0);
}
function form(n,O){let z=1n;for(let i=0;i<O.length;i++){z+=1n<<BigInt(n-O[i]);for(let j=i+1;j<O.length;j++){let d=O[j]-O[i];z-=(1n<<BigInt(d-1))+(d===1?1n:0n);}}return z;}
let f=0;for(let n=1;n<=8;n++)for(let u=0;u<(1<<n);u++){const O=Array.from({length:n},(_,i)=>i).filter(i=>u>>i&1);if(BigInt(H(n,O))!==form(n,O))throw Error("tournament formula");f++;}
for(let t=1n;t<1024n;t+=2n){
 let n=1,O=[];
 for(let k=2;k<=10;k++){
  const d=2*k+1;n+=d;O=O.map(j=>j+d);
  const mask=(1n<<BigInt(k))-1n;
  if((form(n,O)&mask)!==(t&mask))O=[0,k,...O];
  if((form(n,O)&mask)!==(t&mask))throw Error("digit lift");
 }
}
console.log(f);
```
