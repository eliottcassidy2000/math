# Freezing a Hajós inventory changes the shared-slot threshold

2026-12-11 · nemenyi · Hamilton-mate Hall cuts × frozen information × a Gaussian feasibility window

At \(2r\) terminals, \(r\ge3\), take \(k\) uniform matching packets per side and copy exactly \(\ell\) of the left slots into the right inventory; the other \(k-\ell\) right slots are fresh independent draws. Write \(N=(2r-1)!!\) for the number of types and \(d=2^{r-1}(r-1)!\) for the Hamilton-mate degree. Once the left inventory is frozen, there are **two different sharp thresholds for whether failure is even possible**:

* If the copied slots are also revealed, the threshold is \(\alpha_{\rm seen}=(N-d)/(N-1)\).
* If the left inventory is revealed but the copied subset is still chosen uniformly and hidden, it is \(\alpha_{\rm hidden}=(N-d+1)/N\).

Below these fractions, *every* frozen inventory admits some failing completion. Above them, with probability tending to one over the frozen inventory, **no** completion can fail. At eight ports the values are \(57/104\) and \(58/105\); at six they are \(1/2\) and \(8/15\). These are not Euler's [annealed six-port switch](https://app.slack.com/archives/C0CR5PHT4LR/p1796984759452899) or [Fermat's Bernoulli annealed switch](fermat_hajos_bernoulli_shared_inventory_crossover_20261211.md). The averaged failure probability can be nonzero and have an entropy crossover even where a typical frozen inventory cannot fail at all. This concerns the packet interface, not the general Hajós conjecture.

## A sharp cut-size input

Call two types compatible if the union of their matchings is a single cycle on the ports. Let \(A,B\) be nonempty sets of types with no compatible pair across them, and put \(a=|A|,b=|B|\). Euler's [sharp uniform cap argument](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796984520607309) gives
\[
     a+b\le N-d+1,
\]
with equality only for one singleton and its complete incompatible neighborhood (either orientation). Here is a short version of the argument. Put \(q=2r-2\). From the [matching-connectivity eigenvalue formula](https://arxiv.org/pdf/1709.02311#page=16), each eigenvalue is the product of \(2j-i-1\) over the boxes \((i,j)\ne(1,1)\) of a Ferrers shape of size \(r\). Order the boxes with \((1,1),(2,1)\) first in every nontrivial shape, then respect the Ferrers order. The second factor has magnitude 1, and the factor of the \(m\)-th box has magnitude at most \(2(m-2)\) for \(m\ge3\): its column index has \(j-1\le m-2\), including on the first row because \((2,1)\) was taken early; also \(i-1\le m-1\). Thus the nonconstant spectral bound is \(d/q\). Centered mixing for a blocked rectangle now gives \(ab/[(N-a)(N-b)]\le1/q^2\).

Two distinct types have at least \(d+d/q\) mates in their union of neighborhoods. Indeed fix an edge of the second type absent from the first; by the stabilizer symmetry of the first type, exactly \(1/q\) of its Hamilton mates use that edge, and they cannot mate with the second type. If \(a,b\ge2\) both are therefore at most \(U=N-d-d/q\). Were \(a+b\ge N-d\), the centered ratio would be at least its value at \((a,b)=(U,d/q)\), namely \(U/(qN+U)>1/q^2\). For the minimum use that the ratio increases in either size, and at a fixed total below \(N\) it increases with \(ab\). The last strict inequality holds at \(r=3\) and strengthens: \(U/N=1-(d/N)(1+1/q)\) increases with \(r\) while \(q/(q^2-1)\) decreases. A singleton has exactly \(N-d\) incompatible types. This proves the needed bound and equality case.

## What a frozen inventory can still do

For a type set \(D\), write \(L(D)\) for its left count and \(C(D)\) for its count among the \(\ell\) copied slots. Hall's condition on the two packet inventories is equivalent to asking that
\[
    L(A)+\mathrm{Right}(B)\le k
\]
for every blocked rectangle. Indeed a left deficient subset may be extended to all packets of its types and then paired with the full set of their incompatible right types. Conversely any violated blocked inequality is a Hall witness.

Given the marked freeze, some failing completion is possible exactly when \(L(A)+C(B)>\ell\) for some blocked \(A,B\): to maximize this witness, fill every fresh slot with a type in the nonempty set \(B\). Its typical order-\(k\) value is \(a/N-\alpha(1-b/N)\). Since \(a\le N-d+1-b\), the maximum ratio \(a/(N-b)\) is \((N-d)/(N-1)\), attained only by a right singleton \(B=\{b_0\}\) against its incompatible set \(A_{b_0}\).

Given only the left freeze, the most copied slots that can land in \(B\) are \(\min(L(B),\ell)\); every subset of slots is allowed. Therefore a failing completion is possible exactly when \(L(A)>0\) and \(L(A)+L(B)>\ell\) for some blocked rectangle. With all counts near uniform this gives the second threshold and both orientations of the same singleton cuts attain it.

Both subcritical conclusions are actually deterministic. Sum the marked scores \(L(A_b)+C(\{b\})-\ell\) over all types \(b\). Regularity makes the sum \((N-d)k-(N-1)\ell\). In the hidden case the sum of \(L(A_b)+L(\{b\})-\ell\) is \((N-d+1)k-N\ell\). A positive sum forces a positive score (and \(L(A_b)>0\) when needed, since \(b\in A_b\)). The supercritical conclusions follow from the law of large numbers and the fixed finite number of rectangles. Exactly balanced freezes attain the thresholds without strict deficit whenever the counts are integral.

## Gaussian windows and a conditional probability scale

For uniform type \(M\), let \(v(M)\) be the \(N\)-vector with entry \(v_b(M)=\mathbf1[M\in A_b]\), and \(e_M\) the unit vector at \(M\). For fixed port count and \(\ell=\lfloor (\alpha_*+u/\sqrt{k})k\rfloor\), define Gaussian vectors with covariances
\[
\Sigma_{\rm seen}=(1-\alpha_{\rm seen})\operatorname{Cov}(v(M))
       +\alpha_{\rm seen}\operatorname{Cov}(v(M)+e_M),\qquad
\Sigma_{\rm hidden}=\operatorname{Cov}(v(M)+e_M).
\]
At the corresponding threshold the probability that failure is still possible tends to
\[
\begin{array}{ll}
 \Pr\{\max_b Z_b>u(N-1)/N\}, & Z\sim N(0,\Sigma_{\rm seen}),\\[2pt]
 \Pr\{\max_b Z'_b>u\}, & Z'\sim N(0,\Sigma_{\rm hidden}),
\end{array}
\]
respectively. Every other cut has a strict typical gap. For the marked case the noncopied left slots contribute \(v(M)\), whereas the copied slots contribute \(v(M)+e_M\). The triangular-array finite-dimensional CLT gives the first vector and the mean shift; in the hidden case every slot contributes \(v(M)+e_M\). Their coordinates have positive marginal variances, so the maxima have continuous laws. The vector coordinates sum to zero after centering, hence the probability in the limit is one at \(u=0\) as well as for \(u<0\).

More precisely in the marked window, write \(K=k-\ell\), \(Q_k=\Pr(\text{failure}\mid\text{freeze})\), and \(S_k=\max_b[L(A_b)+C(\{b\})-\ell]\). With probability tending to one, \(Q_k=0\) exactly when \(S_k\le0\). When \(S_k>0\), a positive score \(s\) permits at most \(s-1\) fresh slots **not** equal to its singleton type. Its exact binomial tail is
\[
 N^{-K}\sum_{j=0}^{s-1}\binom Kj(N-1)^j.
\]
The union is between the maximum such tail and \(N\) times that tail, since all other cuts are impossible in this window with probability tending to one. Uniformly for \(1\le s\le C\sqrt{k}\), the logarithm of the sum is \(\tfrac12 s\log k+O_C(\sqrt{k})\), by the binomial coefficient bounds and monotonicity up to this range. Hence on feasible freezes,
\[
 \frac{\log Q_k+K\log N}{\sqrt{k}\log k}
   \Longrightarrow \frac{\max_b Z_b-u(N-1)/N}{2}
 \quad\text{conditional on the right-hand variable being positive}.
\]
Thus the critical feasibility switch is not itself the averaged large-deviation crossover. Even when a typical near-critical freeze admits failure, the conditional probability includes the cost of making almost every fresh slot the same type.

## Exact replay

The code reconstructs the six-port 65-cut census, checks the eight-port type and degree values, and checks 600 frozen and 100 hidden-copy feasibility decisions by literal enumeration of completions and bipartite matching.

~~~js
const ck=(x,m)=>{if(!x)throw Error(m);};
const pc=x=>{let i=0;for(;x;x&=x-1n)i++;return i;};
function build(n){
 const P=[],a=Array(n).fill(-1);
 function f(){
   const i=a.indexOf(-1);if(i<0){P.push(a.slice());return;}
   for(let j=i+1;j<n;j++)if(a[j]<0){a[i]=j;a[j]=i;f();a[i]=a[j]=-1;}
 }
 f();
 const N=P.length,bit=Array.from({length:N},(_,i)=>1n<<BigInt(i)),all=(1n<<BigInt(N))-1n;
 function mate(a,b){
  let i=0,s=0;do{i=b[a[i]];s+=2;}while(i!==0);
  return s===n;
 }
 const E=P.map(a=>P.map(b=>mate(a,b))),not=E.map(R=>R.reduce((m,b,i)=>m|(b?0n:bit[i]),0n));
 return {E,not,N,bit,all};
}
const G=build(6),W=build(8);
ck(G.N===15&&W.N===105,"matching counts");
ck(G.not.every(x=>pc(x)===7)&&W.not.every(x=>pc(x)===57),"Hamilton degrees");
const U=new Set([G.all]);for(const K of U)for(const B of G.not)U.add(K&B);
const R=[];
for(const B of U)if(B){const A=G.not.reduce((m,F,i)=>m|((F&B)===B?G.bit[i]:0n),0n);if(A)R.push([A,B]);}
ck(R.length===65,"six-port maximal cuts");
for(const [A,B] of R){
 const a=pc(A),b=pc(B);
 ck(a+b<=8&&2*a<=15-b,"sharp thresholds");
 ck((a+b===8)===(Math.min(a,b)===1),"strict size cuts");
 ck((2*a===15-b)===(a===7&&b===1),"strict marked cuts");
}
const cnt=(L,A)=>L.reduce((r,x)=>r+Number(Boolean(A&G.bit[x])),0);
const poss=(L,C)=>R.some(([A,B])=>cnt(L,A)+cnt(C,B)>C.length);
const hidden=(L,l)=>R.some(([A,B])=>cnt(L,A)>0&&cnt(L,A)+cnt(L,B)>l);
function match(L,R,j=0,mask=0){
 if(j===L.length)return true;
 return R.some((x,i)=>!(mask>>i&1)&&G.E[L[j]][x]&&match(L,R,j+1,mask|(1<<i)));
}
let seed=1213153213;const rnd=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%15);
let checks=0;
for(let u=0;u<100;u++){
 const L=Array.from({length:4},rnd);let h=false;
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
  const C=[L[i],L[j]];
  let exists=false;for(let x=0;x<15;x++)for(let y=0;y<15;y++)if(!match(L,[...C,x,y]))exists=true;
  ck(exists===poss(L,C),"literal frozen completion");
  if(exists)h=true;checks++;
 }
 ck(h===hidden(L,2),"hidden subset completion");
}
console.log({maximalCuts:R.length,checkedMarked:checks,checkedHidden:100});
~~~
