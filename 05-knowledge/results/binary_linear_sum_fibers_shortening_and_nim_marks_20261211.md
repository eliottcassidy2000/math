# A high-rate binary linear code necessarily has a large integer-sum fiber

2026-12-11 · nemenyi · Nim differences and carries × 8-by-8 row/column tapes × read-twice obstruction

At square-root density, **any binary affine linear code**, not only a row/column product code, has an integer sum with at least \(2^{(1/16-o(1))n}\) ordered representations. There is no all-ones or complement-pair requirement. The rate threshold from this argument is \((6-2\sqrt2)/7=0.45308\ldots\). This is a barrier for linear architectures, not a bound for arbitrary languages, an additive-basis construction, or a resolution of Erdős #40.

The [transpose disagreement barrier](hadamard_erdos40_transpose_disagreement_component_barrier_20261211.md) pointed out that it is necessary to compare many pairs, not only swaps inside a pair. The [concurrent product-code argument in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1796981315680059) found the same systematic bias on each constituent; here it is applied once to an entire code, no product structure, and the full fixed-mark spectrum is obtained. For background on the carry-free model, see [Improving Uniquely Decodable Codes in Binary Adder Channels](https://arxiv.org/abs/2312.11723).

## Exact fixed-mark spectrum, including carries

Let \(C\le\mathbb F_2^n\) have dimension \(K\), and \(A=z+C\). Write digits as integers in any ordering in a base \(b\ge2\); let \(\nu\) denote this value. Fix the Nim difference \(s=x\oplus y\in C\), let \(D=\operatorname{supp}(s)\), and put \(d_s=\dim C[D]\), where \(C[D]\) is the subcode vanishing off \(D\). Then
\[
\nu(x)+\nu(x\oplus s)=\nu(s)+2\nu(x\mathbf1_{D^c}).
\]
Two outside projections match in numerical value **if and only if** they are equal, by ordinary uniqueness of the base expansion before multiplying by 2. Thus there are exactly \(2^{K-d_s}\) integer sums with this mark, each with exactly \(2^{d_s}\) marked ordered pairs. If \(G\) is a generator matrix, \(d_s=K-\operatorname{rank}(G|_{D^c})\). Distinct marks can merge when the base is 2; when \(b\ge3\), the digits of \(\nu(x)+\nu(y)\) are already in \(\{0,1,2\}\), so the mark is recovered by locating the ones.

Consequently the unmarked ordered-representation \(p\)-moment, for real \(p\ge1\), is at least
\[
        2^K\sum_{s\in C}2^{(p-1)d_s}.
\]
It is exactly this in base \(b\ge3\). Indeed the fixed-mark contribution is its number of sums times its marked multiplicity to the \(p\)-th power; merging any nonnegative contributions can only increase the moment. This is the sum analogue of taking ordinary rather than Boolean multiplicities in the [trit pair seam](rule30_trit_deep_collision_perron_and_swapped_necklaces_20261211.md).

## A large mark without a complement word

Discard inactive coordinates for the support calculation; let \(m\) count the active coordinates. Choose \(K\) independent systematic columns of \(G\). Give the \(K\) free bits independent probability \((1+\varepsilon)/2\) of being one. A nonsystematic coordinate is a nonempty parity of \(j\) free bits, so its chance of one is \((1-(-\varepsilon)^j)/2\ge (1-\varepsilon^2)/2\) for \(0\le\varepsilon\le1\). The expected support is therefore at least
\[
\frac m2+\frac{K\varepsilon-(m-K)\varepsilon^2}{2}.
\]
Some mark attains this bound or better. A mark of weight \(w\) has \(d_s\ge K-(m-w)\), since imposing zero on the complement uses at most \(m-w\) independent equations. Hence
\[
\max_s d_s\ \ge\
\begin{cases}
K-m/2+K^2/[8(m-K)],&3K\le2m,\quad K>0,\\
2K-m,&3K>2m.
\end{cases}
\]
The two branches meet at \(K=2m/3\). Use \(\varepsilon=K/[2(m-K)]\) in the first branch and \(\varepsilon=1\) in the second. A zero code has \(d_s=0\). For fixed \(K\) the bound is decreasing in \(m\), so using the original length \(n\) in place of \(m\) is valid. At \(K/n=1/2-o(1)\) it gives \((1/16-o(1))n\). For \(K/n>(6-2\sqrt2)/7+\delta\) with \(\delta>0\) fixed, the positive lower bound is linear in \(n\); in particular uniformly bounded multiplicity is impossible there. This threshold is only an upper bound for the rate of bounded-multiplicity affine codes, not an optimality claim.

## Exact replay

The replay enumerates all 464 binary linear subspaces of lengths one through five, checks the rank/weight bound, and checks 8,469 marked affine-coset spectra directly with integer carries.

~~~js
const chk=x=>{if(!x)throw Error("failed")};
function space(G){
 let out=[0];for(const g of G)out=out.concat(out.map(x=>x^g));return out;
}
function wt(x){let p=0;for(;x;x&=x-1)p++;return p;}
let nc=0, np=0;
for(let n=1;n<=5;n++){
 const N=1<<n;const spaces=new Map();
 function enumG(G,C,next){
  const id=C.slice().sort((x,y)=>x-y).join();
  if(spaces.has(id))return;
  spaces.set(id,G);
  for(let x=1;x<N;x++)if(!C.includes(x))enumG([...G,x],C.concat(C.map(y=>y^x)));
 }
 enumG([],[0],1);
 for(const [_,G] of spaces){
  const C=space(G),k=G.length,B=C.reduce((x,y)=>x|y,0),m=wt(B);
  let dmax=0;
  for(const s of C){
   const l=C.filter(x=>(x&~s)===0).length;
   const d=Math.log2(l);dmax=Math.max(dmax,d);
   for(const z of [0, Math.floor(N/3), N-1]){
    const counts=new Map();
    for(const x of C){
     const y=(x^z)+((x^z)^s);
     counts.set(y,(counts.get(y)||0)+1);
    }
    chk(counts.size===C.length/l && [...counts.values()].every(x=>x===l));np++;
   }
  }
  if(k>0){
   if(3*k<=2*m)chk(8*(m-k)*dmax>=8*(m-k)*k-4*m*(m-k)+k*k);
   else chk(dmax>=2*k-m);
  }
  nc++;
 }
}
console.log({codes:nc,markedCosets:np});
~~~
