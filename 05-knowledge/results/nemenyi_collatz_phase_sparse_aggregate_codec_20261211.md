# Sparse aggregate phase decoding by the one-carry circle

The depth-21 finite inverse game has lane values \(V_h(i)=\lfloor(196h+c_i)/97\rfloor\) in the [certified range](https://github.com/eliottcassidy2000/math/commit/c5232bce30306de7141e75c0639f0f60e3a585da), and [all 97 intercept residues occur](https://github.com/eliottcassidy2000/math/commit/208a06a4ef9518953b8f162637d4e90d59415d41). This extends the [adjacent-sum aggregate inversion](https://app.slack.com/archives/C0CR5PHT4LR/p1797028340275839) to **arbitrary partial samples**. It uses no lane scan or branch graph, and does not compute the physical histogram. It is an independent aggregate audit, not a replacement for [the one-frame decoder with the branch graph](https://github.com/eliottcassidy2000/math/commit/6a97939743cde64001263e567001a6582de5b8b8).

## Exact block sums from any subset of frame totals

More generally, suppose \(V_h(i)=\lfloor(ah+c_i)/q\rfloor\) for \(N\) lanes, \(\gcd(a,q)=1\), \(q>1\). Let \(n_j\) be the count of lanes with \(c_i\equiv j\pmod q\), and \(S_h=\sum_iV_h(i)\). Choose \(L\) such that \(aL=bq+1\). At lag \(L\) there is exactly one carry:
\[
S_{h+L}-S_h-bN=n_{q-1-ah\bmod q}.
\]
Fix an origin \(H\) and order the \(q\) available frames by the physical horizons \(H+(Lk\bmod q)\), \(0\le k<q\). Define the corrected total
\[
 A_k=S_{H+(Lk\bmod q)}+\bigl(a\lfloor Lk/q\rfloor-bk\bigr)N.
\]
By \(S_{h+q}=S_h+aN\), the same formula lifts to \(A_{k+q}=A_k+N\). Its consecutive differences are
\[
 A_{k+1}-A_k=n_{q-1-aH-k\bmod q}.
\]
Thus observing \(r\) distinct totals partitions the phase labels into \(r\) cyclic intervals in **one-carry order**, and determines the mass of each interval by one difference. The wrap interval uses the observed first value plus \(N\). These interval masses are all the histogram information in the sample if only the floor law is used: they determine all observed totals up to the common baseline; shifting one lane's intercept by an integer multiple of \(q\) changes the baseline by an arbitrary integer and keeps the histogram unchanged.

For depth 21 choose \(L=49\), \(b=99\), since \(196\cdot49=99\cdot97+1\). Full sampling reads one bin per difference directly instead of using an alternating inverse. Omit one frame: exactly the two bins adjacent to that omitted boundary merge into a single sum \(M\), leaving \(M-1\) possibilities for their positive counts. The other 95 bins are read exactly.

## Sharp partial-read tradeoff

If all labels occur, let \(\ell_j\) denote interval lengths and \(M_j\) their measured masses. The exact number of compatible positive histograms is
\[
\prod_{j=1}^{r}\binom{M_j-1}{\ell_j-1}.
\]
For real-valued reconstruction under coordinatewise maximum error, the optimal estimate is constant \(M_j/\ell_j\) on each interval. Indeed the residual \(M_j-\ell_j\) above the one-per-label baseline can all be put at the coordinate with the smallest predicted value; uniform allocation attains the lower bound. The sharp conditional error is
\[
\max_j (M_j-\ell_j)(1-1/\ell_j).
\]
The worst case over positive histograms puts all \(N-q\) surplus lanes into a longest interval. Therefore cuts as equally spaced as possible in the one-carry order are optimal for \(r\) reads, with worst-case error
\[
 (N-q)\bigl(1-1/\lceil q/r\rceil\bigr).
\]
This is an aggregate-only information bound. Physical branch constraints may make real histograms easier to recover.

## Exact replay

Exhaustively checks the interval equations and the fiber-size product for all positive histograms of mass \(q+3\), all nonempty sample sets, and every coprime candidate slope with \(2\le q\le8\), \(q<a<2q\). Expected: 198,556 histogram/sample pairs.

~~~js
const mod=(a,q)=>((a%q)+q)%q;
function comp(N,q){
 if(q===1)return [[N]];
 return Array.from({length:N-q+1},(_,k)=>k+1)
  .flatMap(k=>comp(N-k,q-1).map(x=>[k,...x]));
}
function choose(n,k){let x=1;for(let j=1;j<=k;j++)x=x*(n-j+1)/j;return x;}
function check(q,a){
 const L=Array.from({length:q},(_,j)=>j).find(j=>a*j%q===1);
 const c=(a*L-1)/q,N=q+3,H=23;
 const hist=comp(N,q);
 const all=hist.map(n=>{
  const S=h=>n.reduce((s,x,j)=>s+x*Math.floor((a*h+j)/q),0);
  return [n,Array.from({length:q+1},(_,k)=>
   S(H+mod(L*k,q))+(a*Math.floor(L*k/q)-c*k)*N)];
 });
 let tests=0;
 for(let mask=1;mask<1<<q;mask++){
  const K=Array.from({length:q},(_,j)=>j).filter(j=>mask>>j&1);
  const pairs=K.map((k,j)=>[k,K[j+1]??K[0]+q]);
  const seen=new Map();
  for(const [n,A] of all){
   const ext=k=>A[k%q]+Math.floor(k/q)*N;
   const B=pairs.map(([k,m])=>ext(m)-ext(k));
   for(let j=0;j<B.length;j++){
    const [k,m]=pairs[j];let s=0;
    for(let i=k;i<m;i++)s+=n[mod(q-1-a*H-i,q)];
    if(s!==B[j])throw Error("wrong block");
   }
   const key=B.join(","), x=seen.get(key)??[0,1];
   x[0]++;
   x[1]=B.reduce((prod,M,j)=>prod*choose(M-1,pairs[j][1]-pairs[j][0]-1),1);
   seen.set(key,x);tests++;
  }
  for(const [actual,pred] of seen.values())if(actual!==pred)throw Error("wrong fiber size");
 }
 return tests;
}
let tests=0;
for(let q=2;q<=8;q++)for(let a=q+1;a<2*q;a++)
 if(Array.from({length:q},(_,j)=>j).some(j=>a*j%q===1))tests+=check(q,a);
console.log(tests);
~~~
