# A Hankel completion test and sparse BCH pairs at distances 15/16 and 17/18

Extend the seminar's [five/six-tap witnesses](slack_seminar_five_six_sparse_bch_4_to_20_20261210.md) and [higher-degree chain construction](slack_seminar_high_degree_sparse_bch_20261210.md). The completion problem for a planted chain has a single exact test; no enumeration of the missing taps is necessary.

## The completion oracle

Work in a finite field \(K\) of characteristic two. Suppose the target power sums \(p_1,\ldots,p_{2u}\) for the \(u\) *missing* labels satisfy \(p_{2j}=p_j^2\) for \(1\le j\le u\). Form the \(u\)-by-\(u\) Hankel matrix \(H_{ij}=p_{1+i+j}\) for \(0\le i,j<u\). Then a set of exactly \(u\) distinct nonzero labels with these power sums exists if and only if:

1. \(H\) is invertible;
2. solving \(Hc=(p_{u+1},\ldots,p_{2u})^{\mathsf T}\) gives a polynomial \(Q(X)=X^u+\sum_{j=0}^{u-1}c_jX^j\) that splits into \(u\) distinct nonzero roots in \(K\).

If it exists, that set is unique and consists of the roots of \(Q\). Extra prescribed moments beyond \(2u\) can be checked by the same order-\(u\) recurrence before attempting to split. In particular the two-chain search uses one extra odd-moment test before splitting.

Proof. If the \(u\) labels \(x_\nu\) exist, \(H=V\operatorname{diag}(x_\nu)V^{\mathsf T}\), with \(V_{i\nu}=x_\nu^i\) the invertible Vandermonde matrix. The coefficients of their root polynomial solve the displayed system. Conversely, if \(Q\) splits as specified, use an invertible Vandermonde system to write \(p_j=\sum_\nu w_\nu x_\nu^j\) for \(1\le j\le u\). The Hankel solve then gives the same expression through \(2u\) by recurrence. Squaring the first \(u\) expressions and comparing to the prescribed \(p_{2j}\) gives
\[
\sum_\nu (w_\nu^2-w_\nu)x_\nu^{2j}=0 \quad(1\le j\le u).
\]
The squared labels are distinct and nonzero, so this system forces \(w_\nu\in\mathbb F_2\). The nonsingular Hankel matrix forces all \(w_\nu\ne0\) by its Vandermonde factorization. Hence all weights are one.

This also quantifies the limit of guessing missing terms: there are exactly \(\binom{|K|-1}{u}\) completable \(u\)-tuples of odd moments out of \(|K|^u\), by uniqueness. For a uniformly sampled odd-moment tuple this is asymptotic to \(1/u!\) for fixed \(u\); no claim of uniformity is needed or made for the tuples from a planted progression. Splitting can be checked without finding roots first, by \(Q(0)\ne0\) and \(X^{|K|}\equiv X\bmod Q\).

## A new checked rung

Use \(K=\mathbb F_2[X]/(X^{17}+X^3+1)\), \(\alpha=X\bmod P\), with clock length \(N=131071\). At designed odd distance \(15\), plant the eight-term chain with step \(1529\) starting at zero. The completion formula yields the taps
\[
0,1529,3058,4587,6116,7645,9174,10703,34940,41249,62877,75609,79639,97131,126094.
\]
The replay below scans the entire clock. The only roots are the binary Frobenius orbits of \(\alpha,\alpha^3,\ldots,\alpha^{13}\), of combined size \(119\). Consequently the cyclic shifts span a \([131071,130952,15]\) code. The distance lower bound follows from the Vandermonde test at consecutive exponents \(1,\ldots,14\), and the generator itself has weight 15. Each output occurs in exactly 15 shifts before extracting a basis.

Multiplying by \(1+X^{1529}\) cancels the seven overlapping taps of the planted chain and gives 16 taps. Because \(1529\) is coprime to \(N\), the multiplier adds just the root 1, so its shifts generate the even subcode. For each odd-generator tap \(x\) omit even shift \(x\) (tap zero is in the even generator). These 15 omissions preserve rank: the relation columns on even shifts are evaluations at the designed roots with inverse-clock indices, and at every set of 15 distinct indices the consecutive powers \(0,\ldots,14\) form a nonsingular Vandermonde minor. Extract an even basis after those omissions, then add the odd generator with one new parity coordinate. Every original coordinate charged by that row was relieved by a distinct omitted shift. The result is a \([131072,130952,16]\) code with at most 16 inputs per output. Thus this gives an explicit example at the same distance as the four-by-four tensor without the tensor boundary overhead.


The same oracle gives the next rung over the polynomial \(X^{19}+X^5+X^2+X+1\) (bitmask \(\mathtt{0x80027}\)). With a nine-term planted chain of step \(29233\), the odd taps are
\[
0,29233,58466,87699,101726,116932,146165,167401,175398,
204631,233864,263141,280708,385477,405215,419217,500783.
\]
The full root set is the union of the designed orbits through exponent \(15\), of size \(152\). Multiplication by the step factor gives 18 taps, and the same omission argument applies. This certifies \([524287,524135,17]\) and \([524288,524135,18]\), each with reading arity at most its distance.

## Exact standalone replay
~~~js

function verify(s,P,t,step,taps,evenExpected,r) {
 const q=2**s,n=q-1,E=new Uint32Array(n),seen=new Uint8Array(q);
 let a=1;for(let k=0;k<n;k++){
   if(!a||seen[a])throw Error("primitive");
   E[k]=a;seen[a]=1;a<<=1;if(a&q)a^=P;
 }
 if(a!==1)throw Error("period");
 const wanted=new Set();
 for(let l=1;l<=2*t;l++){
   let k=l;do{wanted.add(k);k=2*k%n}while(k!==l);
 }
 if(n-wanted.size!==r||new Set(taps).size!==2*t+1)throw Error("rank or weights");
 for(let k=0;k<n;k++){
   let sum=0;for(const j of taps)sum^=E[(j*k)%n];
   if((sum===0)!==wanted.has(k))throw Error("zero at "+k);
 }
 const even=new Set(taps);
 for(const j of taps){const k=(j+step)%n;if(even.has(k))even.delete(k);else even.add(k);}
 const got=[...even].sort((a,b)=>a-b);
 if(got.length!==2*t+2||got.some((x,i)=>x!==evenExpected[i]))throw Error("even taps");
 if(!even.has(0)||!E[step])throw Error("omission data");
 const gcd=(a,b)=>b?gcd(b,a%b):a;if(gcd(step,n)!==1)throw Error("step");
 return [s,n,r,2*t+1,n+1,r,2*t+2];
}
console.log(verify(...[17,131081,7,1529,[0,1529,3058,4587,6116,7645,9174,10703,34940,41249,62877,75609,79639,97131,126094],[0,12232,34940,36469,41249,42778,62877,64406,75609,77138,79639,81168,97131,98660,126094,127623],130952]));
console.log(verify(...[19,524327,8,29233,[0,29233,58466,87699,101726,116932,146165,167401,175398,204631,233864,263141,280708,385477,405215,419217,500783],[0,5729,101726,130959,167401,196634,263097,263141,280708,292374,309941,385477,405215,414710,419217,434448,448450,500783],524135]));
~~~
