# Sharp small-event gluing for shifted valuation lists

Let \(a_1,\ldots,a_s\) be distinct fixed integers, \(s\ge2\). Let \(P\) be the law of all the lists \(v_p(n-a_j)\) from one Haar integer \(n\), and \(Q\) the law of the same lists sampled from independent Haar integers, one per phase. This is a comparison of valuation observations, not of the full adèlic coordinates. Put
\[
 \Phi(\delta)=\sup_{Q(E)\le\delta}P(E).
\]
Then
\[
 \Phi(\delta)\sim K_{\boldsymbol a}\,\delta
       [\log\log(1/\delta)]^{s-1}.
\]
Here \(B\) consists of the primes \(p\le s\) and the primes dividing at least one phase difference. If \(M_p\) is the maximum local likelihood ratio, then
\[
 K_{\boldsymbol a}=e^{\gamma(s-1)}
     \prod_{p\in B} M_p(1-1/p)^{s-1}.
\]
For two phases the constant simplifies to **\(e^\gamma|a_1-a_2|\)**. The order and constant apply to the supremum over all measurable events; they need not be attained within the class of staircase compression errors.

This sharpens [Gauss's two-phase \(L^2\) gluing estimate](https://github.com/eliottcassidy2000/math/commit/9b5831b9800a3ebd8a03d9ff811622401a90b455). Its Ferrers envelope has product error at most \(1/K\) for \(K\) bins, so its same-integer Haar error is at most \((e^\gamma|a_1-a_2|+o(1))\,(\log\log K)/K\) as \(K\to\infty\). This improves the compression error, not the proven class for Erdős #25.

## Local likelihoods

For \(p\notin B\) the genuine list has either all zero valuations or exactly one positive coordinate. Write \(\ell_p=P_p/Q_p\). Its two positive values and their independent-law masses are
\[
\begin{array}{c|c|c}
 &\ell_p& Q_p\\
 0\text{ positive}& (1-s/p)/(1-1/p)^s &(1-1/p)^s\\
 1\text{ positive}& (1-1/p)^{-(s-1)} & (s/p)(1-1/p)^{s-1}.
\end{array}
\]
The other cells have likelihood zero. In particular the all-zero value is \(1+O_s(p^{-2})\) and at most one, and \(M_p=(1-1/p)^{-(s-1)}\).

For any bad prime set \(D_p=1+\max_{i<j}v_p(a_i-a_j)\). The maximum is exactly the largest ratio in the finite residue calculation modulo \(p^{D_p}\), using truncated valuations. To see this, in a compatible cell there is at most one coordinate of depth \(\ge D_p\). If there is one, all other true valuations are fixed by that coordinate's phase and the depth-\(D_p\) congruence; under both laws refining the lone tail has the same geometric conditional distribution. If there is no such coordinate, the cell is already exact. Incompatible cells have likelihood zero. In the two-phase case at \(h=v_p(a_1-a_2)\), the largest ratio is \(p^h/(1-1/p)\), attained by any cell with precisely one coordinate above \(h\) and the other at \(h\); inspection of the remaining cells gives smaller ratios. This evaluates the constant as stated.

The global likelihood \(\ell=dP/dQ\) is the limit of finite prime likelihood products: their \(Q\)-second moments are bounded since the local second moment is \(1+O_s(p^{-2})\) at good primes and finite at the finitely many other primes. The mean-one martingale converges in \(L^2\), with the correct integrals on finite cylinders. By [Mertens' prime product theorem](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/),
\[
 \prod_{p\le x} M_p\sim K_{\boldsymbol a}(\log x)^{s-1}.
\]

## Upper envelope

Take a real \(t\) large enough that all bad primes are \(<t\). For \(p>t\), the single-positive value satisfies \(M_p^t\le1+O_s(t/p)\), because \(t/p\le1\), and that cell has \(Q_p\)-probability \(O_s(1/p)\). Consequently \(E_Q\ell_p^t\le 1+O_s(t/p^2)\). The product of these upper bounds for \(p>t\) is \(\exp(O_s(1))\), even summing \(p^{-2}\) over all integers \(>t\). For \(p\le t\) use the maximum ratio. Fatou's lemma along an almost surely convergent subsequence of finite products gives
\[
 \|\ell\|_t\le \bigl(\prod_{p\le t}M_p\bigr)\exp(O_s(1/t)).
\]
Put \(L=\log(1/\delta)\) and \(t=L\log L\). Hölder gives \(P(E)\le\|\ell\|_t\delta^{1-1/t}\), and \(\log t\sim\log L\), \(\delta^{-1/t}=1+o(1)\). This yields the upper bound with the stated constant.

## Matching lower envelope

Put \(x=L/(\log L)^2\). At every prime up to \(x\), require a cell attaining the maximum, allowing every single-positive cell at a good prime and using any maximizing truncated cell at a bad prime. This cylinder \(A\) has likelihood factor \(\prod_{p\le x}M_p\) and \(Q(A)\ge\exp(-O_s(x\log x))=\exp(-o(L))\): the good-prime log probabilities cost at most \(O_s(\log p)\) each. Beyond \(x\) exclude any prime with two or more positive coordinates, a \(Q\)-loss \(O_s(1/x)\) by the union bound. On the surviving tail, each likelihood is at least its all-zero value, whose product is \(1-O_s(1/x)\). The finite products therefore give the same lower bound for the limiting likelihood on this event. The tail product law is nonatomic: the largest local atom has mass \((1-1/p)^s\) at every large prime, and the product of those masses is zero. Thus inside the intersection we can choose a measurable subset of \(Q\)-mass exactly \(\delta\). Since \(\log x\sim\log L\), integrating the lower bound on its likelihood matches the upper constant.

## Replay

The exact residue replay compares the local maximum at three truncation depths, including 49 phase/prime boards, 98 depth refinements and 69,044 residue draws. The good-prime maxima and all-zero masses are independently tested on 108 of the finite laws.


```js
const vp=(n,p,D)=>{let a=0;while(a<D&&n%p===0){++a;n/=p}return a};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const prod=(a)=>a.reduce((x,y)=>x*y,1n);
const cases = [[0,1],[0,2],[0,1,2],[0,2,4],[0,1,2,3],[0,2,4,8],[0,6,12,36]];
let boards=0,refinements=0,regular=0,draws=0;
for(const phases of cases)for(const p of [2,3,5,7,11,13,17]){
 const s=phases.length,D=1+Math.max(...phases.flatMap((a,i)=>phases.slice(i+1).map(b=>vp(a-b,p,20))));
 let prev;
 for(const d of [D,D+1,D+2]){
  const M=p**d,N=BigInt(M),C=new Map(),v=Array.from({length:d+1},(_,i)=>BigInt(i===d?1:M/p**i-M/p**(i+1)));
  for(let n=0;n<M;n++){const k=phases.map(x=>vp(n-x,p,d)).join(',');C.set(k,1+(C.get(k)||0));draws++;}
  let max=[0n,1n];for(const [k,c] of C){
   const num=BigInt(c)*N**BigInt(s-1),den=prod(k.split(',').map(i=>v[+i]));
   if(max[0]*den<num*max[1]){const g=gcd(num,den); max=[num/g,den/g]}
  }
  if(prev){if(String(prev)!==String(max))throw Error('truncation');refinements++}
  prev=max;
  if(D===1&&p>s){
   if(max[0]*BigInt(p-1)**BigInt(s-1)!==max[1]*BigInt(p)**BigInt(s-1))throw Error('good maximum');
   const z=BigInt(C.get(phases.map(()=>0).join(',')));
   if(z*BigInt(p)!==BigInt(p-s)*N)throw Error('good zero probability');
   regular++;
  }
 }
 boards++;
}
console.log({boards,refinements,regular,draws});
```
