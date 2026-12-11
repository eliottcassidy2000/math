# An exact phase-sensitive CRT core for Erdős #25 banks

The [shared-core startup theorem](https://github.com/eliottcassidy2000/math/commit/5c768b0be0df49edd93dac27d56a1d6bc0495466) starts with globally coprime private factors. But the sieve only needs that property **inside each occupied core class**. Different classes can reuse the same large primes. This note gives an exact criterion for the least such core, a transfer of the startup estimate, and a set-cover lower bound on the complexity of exact optimization. It is not a reduction of arbitrary Erdős #25 input to inexpensive banks.

## Exact criterion

Given tests \(n\equiv a_i\bmod q_i\), condition on \(n=t+Dm\). Put \(d_i=\gcd(q_i,D)\), \(c_i=q_i/d_i\). A test is live precisely when \(t\equiv a_i\bmod d_i\); its quotient test is a single class modulo \(c_i\), because \(D/d_i\) is invertible modulo \(c_i\). It is **not** necessary to require \((c_i,D)=1\).

Write \(g_{ij}=\gcd(q_i,q_j)\). The two live conditions can hold in the same core class exactly when \(\gcd(D,g_{ij})\mid(a_i-a_j)\). Their quotient moduli are coprime exactly when \(g_{ij}\mid D\), by comparing prime exponents. Thus the necessary and sufficient condition on the core is
\[
 \forall i<j:\quad g_{ij}\mid D
 \quad\text{or}\quad
 \gcd(D,g_{ij})\nmid(a_i-a_j). \tag{*}
\]
It makes the Haar indicators jointly independent in every core class by CRT. It is also necessary even just for pairwise independence of the live tests: two noncoprime single congruences have intersection either zero or \(\gcd(c_i,c_j)/(c_ic_j)\), neither equal to \(1/(c_ic_j)\).

If the original phases are ignored, the smallest core is \(D_{\rm all}=\operatorname{lcm}_{i<j}g_{ij}\). In contrast, let \(P>5\) be an odd prime, and take tests \(0\bmod 6P\) and \(P\bmod 10P\). Then \((*)\) needs just the core \(D=2\), whereas \(D_{\rm all}=2P\). The quotient factors share \(P\) but are never live together. For more than two core classes, the same idea allows separate coprime lists to recycle the same private primes across many tags.

## The least core is a weighted covering problem

All pairs with \(g_{ij}\mid a_i-a_j\) are compatible originally and force \(g_{ij}\mid D\). Pay their least common multiple \(D_0\) first. For every other pair not already separated, it suffices and is necessary to buy at least one of the thresholds
\[
 p^{1+v_p(a_i-a_j)},\qquad p\mid g_{ij},\quad v_p(a_i-a_j)<v_p(g_{ij}).
\]
No other thresholds are needed. Indeed, if \(g_{ij}\mid D\) for such an incompatible pair, a separating digit has already been bought. A prime-power item \(p^k\) covers all pairs separated by that exponent or any lower one, for incremental cost \((k-v_p(D_0))\log p\). Selecting two powers of the same prime is dominated by selecting only the larger. This weighted set cover minimizes \(\log D-\log D_0\) exactly. An optimum always divides \(D_{\rm all}\). For a decision threshold one can test integer products directly rather than rounding logarithms.

**Exact optimization is NP-hard even with distinct, factored moduli.** Reduce the [Set Cover problem](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf). Assign a distinct odd prime \(p_s\) to each set, and a distinct residue modulo a power of two \(Q\) to each ground element, plus one extra tag. For each ground element \(e\) use two test moduli
\[
 Q\!\prod_{s:\,e\in s}p_s^{k_s}\cdot r_{e,0},
 \qquad
 Q\!\prod_{s:\,e\in s}p_s^{k_s}\cdot r_{e,1},
\]
where every helper prime \(r\) is unique and disjoint from the set and tag primes. Give the two tests the same tag for \(e\), but choose phases \(0\) and \(p_s^{k_s-1}\) modulo every set prime power in their common support. Two additional tests share just \(Q\) with both phases agreeing on the extra tag, forcing \(Q\mid D\). Tests for different ground elements are separated by their tags once \(Q\) is paid. Within a tag, exactly the purchased powers \(p_s^{k_s}\) can separate its pair. The helper primes make all test moduli distinct and have no effect on the objective.

To encode unweighted cardinality, let \(\ell=\lceil\log_2\max p_s\rceil\), choose \(B>\ell\) times the number of sets, and take \(k_s\) minimal with \(p_s^{k_s}\ge2^B\). Every full item power lies in \([2^B,2^{B+\ell})\), so a product of at most \(k\) selected powers lies below \(2^{k(B+\ell)}\) and any product of at least \(k+1\) is larger. The decision threshold \(Q\,2^{k(B+\ell)}\) encodes the cardinality bound. Distinct small primes can be found by sieving a polynomial range, and these exponents have polynomial bit cost. The criterion \((*)\) is itself polynomial-time to check by gcds, so the decision version is NP-complete.

## Startup over phase-separated core classes

The shared-core startup bound carries over under \((*)\), assuming for this transfer that every \(c_i\ge2\). With \(M\) rules, Haar hit mass \(\mu\ge\exp(-(I_0+o(1))j)\), and fixed \(\varepsilon>0\), it gives relative \(1+o(1)\) raw counts on all intervals of length
\[
 X\ge D\exp\!\left((I_0+\varepsilon)\frac{j\log M}{\log j}\right).
\]
The proof in the shared-core note works chart by chart: choose distinct witness primes only among the live factors in that chart. Its tail mass bound uses at most \(M\) witnesses; its head-size bound uses only distinctness within the chart, and the overloaded-head trimming and coefficient-mass estimate are already uniform across charts. The Haar lower bound ensures **some** chart has at least that probability, so the factorial bound on its load still yields \(\log\log M\gg j\), enough for the same universal cutoff \(Y\). Unit CRT errors are incurred only for live subsets and are summed over the \(D\) charts. The quotient arithmetic at the start remains exact when some residual primes also divide \(D\). This transfers the count bound without introducing a claim for deterministic live tests (\(c_i=1\)) or for the unrestricted activated union.

Archive cues: [compatible gcd charges](https://github.com/eliottcassidy2000/math/commit/6794a215d8d52d28976007a5bdfea0717fdad35f) suggested making actual phase coexistence part of the obstruction; [prime-power tower thresholds](https://github.com/eliottcassidy2000/math/commit/153d17c527aef3552e9dc70dd7e7e66691e7a83e) suggested charging the first separating digit rather than the whole overlap; [the conflict-graph contraction audit](https://github.com/eliottcassidy2000/math/commit/858a5a4356f3f5fed75514612ff710a3f4eaed4a) suggested testing what a single chosen core is allowed to forget before drawing a conclusion from a projected bank.

## Replay

The script compares the pair criterion with every live core class on 7,650 small test/core combinations, tests 85 minimum cores, and checks 48 exact Set Cover encodings and thresholds.

```js
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
const lcm=(a,b)=>a/gcd(a,b)*b;
function crit(B,D){
 for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){
  const g=gcd(B[i][0],B[j][0]),h=gcd(g,D),d=B[i][1]-B[j][1];
  if(d%h===0n&&h!==g)return false;
 }
 return true;
}
function brute(B,D){
 for(let r=0n;r<D;r++){
  let live=B.map(([q,a])=>{const d=gcd(q,D);return (r-a)%d===0n?q/d:0n}).filter(Boolean);
  for(let i=0;i<live.length;i++)for(let j=i+1;j<live.length;j++)if(gcd(live[i],live[j])!==1n)return false;
 }
 return true;
}
let seed=917;const U=m=>((seed=(Math.imul(1664525,seed)+1013904223)>>>0)>>>8)%m;
let small=0, minima=0;
for(let l=0;l<85;l++){
 const B=Array.from({length:2+U(5)},()=>[BigInt(2+U(14)),BigInt(U(60)-30)]);
 for(let D=1n;D<=90n;D++){if(crit(B,D)!==brute(B,D))throw Error("pair criterion");small++;}
 let G=1n;for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++)G=lcm(G,gcd(B[i][0],B[j][0]));
 let C=1n;while(G%C!==0n||!crit(B,C))C++;
 for(let D=1n;D<C;D++)if(crit(B,D))throw Error("restriction");minima++;
}
function eg(a,b){if(!b)return [1n,0n];const [x,y]=eg(b,a%b);return [y,x-(a/b)*y]}
function crt(V){
 let a=0n,q=1n;for(const [n,b] of V){
  const [v]=eg(q,n),h=((b-a)*v%n+n)%n;
  a+=q*h;q*=n;
 }return [q,a];
}
function encode(S,m){
 const P=[3n,5n,7n,11n].slice(0,m),H=[13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,53n,59n];
 const ell=Math.ceil(Math.log2(Number(P.at(-1)))),b=BigInt(m*ell+1),W=P.map(p=>{let w=p;while(w<2n**b)w*=p;return w});
 let Q=1n;while(Q<=S.length)Q*=2n;
 const B=[];let z=0;
 for(const [e,mask] of S.entries())for(const side of [0n,1n]){
  const row=[[Q,BigInt(e)],[H[z++],0n]];
  for(let i=0;i<m;i++)if(mask>>i&1)row.push([W[i],side*(W[i]/P[i])]);
  B.push(crt(row));
 }
 for(let i=0;i<2;i++)B.push(crt([[Q,BigInt(S.length)],[H[z++],0n]]));
 return [Q,W,B,b,ell];
}
let encoded=0;
for(let i=0;i<48;i++){
 const m=2+U(3),S=Array.from({length:1+U(5)},()=>1+U((1<<m)-1));
 const [Q,W,B,b,ell]=encode(S,m);
 if(new Set(B.map(x=>String(x[0]))).size!==B.length)throw Error("not distinct");
 let card=m+1,best=null;
 for(let s=0;s<1<<m;s++){
  let D=Q,k=0;W.forEach((w,j)=>{if(s>>j&1){D*=w;k++;}});
  let cover=S.every(x=>x&s);
  if(cover!==crit(B,D))throw Error("encoding");
  if(cover){card=Math.min(card,k);if(best===null||D<best)best=D;}
 }
 for(let k=0;k<=m;k++)if((best<=Q*2n**(BigInt(k)*(b+BigInt(ell))))!==(card<=k))throw Error("decision threshold");
 encoded++;
}
const P=101n, ex=[[6n*P,0n],[10n*P,P]];
if(!crit(ex,2n)||crit(ex,1n)||crit(ex,P))throw Error("saving example");
console.log({small,minima,encoded});
```
