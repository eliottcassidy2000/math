# Rule 30 same-foot probes remember arbitrarily long quiet runs

Distinct leftmost inputs give independent fair probes by left permutivity. The other extreme, a single right-moving diagonal with the **same** leftmost input, has exact temporal memory. Along that diagonal and with a fair independent tape, after $r$ quiet increments and then a flip, the probability of one further flip is
$$
 \frac34\quad(r\ \mathrm{even}),\qquad
 \frac7{12}\quad(r\ \mathrm{odd}).
$$
Thus **no finite suffix length gives a Markov prediction**. In worst-history one-step probability error, every fixed-suffix model incurs at least $1/12$. This is a rare-history obstruction, not a lower bound on the average prediction error.

More generally for *every* iid bias $0<\theta<1$, the five-flip packet after a quiet run has exact eventual period four as a function of run length. In particular the process is never a time-homogeneous finite-order Markov chain. A finite homogeneous hidden Markov representation, if one exists, needs at least four states and a period divisible by four in an accessible component of its quiet transition. No claim is made about the trace of a single live initial seed.

## Rotate the cone about the leftmost input

Write $A_t(j)=X_t(j+t)$ so the diagonal is $A_t(0)$. Its increment is $A_t(1)\vee A_t(2)$, independent of the initial bit $A_0(0)$. The moving coordinates obey
$$
 A_{t+1}(j)=A_t(j)\oplus(A_t(j+1)\vee A_t(j+2)).
$$
Let $Z_t=1$ mean no flip, i.e. both neighbors are zero. The event $Z_0=\cdots=Z_{r-1}=1$ is **exactly** the event that the first $2r$ right-tape bits are zero.

To prove this, place a boundary at the end of a known zero prefix of length $2r$. The zero prefix shortens by two per time step, with no condition on what happens further right. Write its adjoining tape as a word $x$, low bit first; in boundary-following coordinates the tail is transformed by
$$
 [T(x)]_i=x_{i-2}\oplus(x_{i-1}\vee x_i),\qquad x_i=0\text{ for }i<0 .
$$
On the first two tail bits this is $(u,v)\mapsto(u,u\vee v)$, idempotent. At time $r$ the first two tail bits occupy $A_r(1),A_r(2)$, so those bits are both zero exactly if the next pair of initial inputs was zero. Starting with the empty prefix proves the equivalence inductively. This is the zero-boundary moving diagonal map; its role here is to give conditional laws, not simply periods of a deterministic diagonal. See [Rowland's analysis of Rule 30 diagonal structure](https://content.wolfram.com/sites/13/2023/02/16-3-4.pdf).

Conditional on the first $r$ quiet symbols, the fresh tail is still iid Bernoulli $\theta$. To read the next $h$ symbols, sample its first $2h$ bits, iterate $T^r$, then at step $t=0,\ldots,h-1$ test whether positions $2t,2t+1$ of $T^t$ of the resulting word are both zero. The finite clock is exact for any $r$, irrespective of how far back that prefix extends.

## Four bits give a quantitative fair-tape obstruction

On width four, the two-symbol readout $O$ satisfies $O(T^2 x)=O(x)$ on all 16 states. Its counts on fresh fair input, in order $00,10,01,11$ with the first symbol stored low and $1$ meaning quiet, are
$$
 \begin{array}{c|rrrr}
 r\text{ even}&9&3&3&1\\
 r\text{ odd}&7&3&5&1 .
 \end{array}
$$
Both rows give probability $3/4$ that the next symbol is a flip. Dividing the both-flip cells by that probability gives $3/4$ and $7/12$ for one further flip. Histories $1^r0$ of the quiet indicators have the same arbitrarily long suffix but differ in parity and each has positive probability. The same applies to the actual bit histories $0^{r+1}1$: the independent initial bit selects the initial zero, then a quiet run followed by a flip. A single suffix-based probability must err by at least half the gap $1/6$ on one of these histories. For fair input the processes are stationary, since one step maps each finite row segment to fair independent bits by triangular inversion conditional on its two inputs on the right. The obstruction therefore also excludes a stationary finite-order Markov law, not just one preferred initialization.

## Ten bits give a bias-uniform four-phase obstruction

On width ten, $T^{15}=T^{11}$ on all 1,024 states, so the conditional five-flip probability $f_r$ is periodic with period dividing four for $r\ge11$. The difference $f_{12}-f_{14}$ has Bernoulli weight coefficients, in weights $0,\ldots,10$,
$$
 (0,1,0,2,5,1,4,4,1,0,0).
$$
Here a coefficient of weight $j$ multiplies $\theta^j(1-\theta)^{10-j}$, with no binomial factor because the coefficient already counts states. Every coefficient is nonnegative, at least one is positive, and therefore the difference is strictly positive for every nontrivial bias. This proves **exact** eventual period four. Histories $1^r$ of arbitrarily large lengths, with identical long suffixes, have different future packet laws. For a homogeneous finite-order Markov chain the entire future law must agree whenever the last fixed number of symbols agree. The actual bit sequence has the same obstruction by conditioning also on its initial zero, then reading the next five alternating bits.

For the hidden-state bound, suppose $Z$ has a finite nonnegative matrix presentation with initial row $\alpha$ and matrices $M_0,M_1$ whose sum is stochastic. Put $\lambda=(1-\theta)^2$. The exact quiet probability says $\alpha M_1^r\mathbf1=\lambda^r$; restricting to states accessible by quiet transitions, the spectral radius of $M_1$ is exactly $\lambda$. Indeed for any such state $i$ a positive-probability path from $\alpha$ gives $(M_1^r\mathbf1)_i\le C_i\lambda^r$, while the exact scalar growth gives the opposite spectral bound. The five-flip continuation satisfies
$$
 \alpha M_1^r M_0^5\mathbf1=\lambda^r f_r.
$$
The exact four-phase tail with $f_{12}\ne f_{14}$ has a nonzero Fourier mode at $i$ or $-i$ (indeed both by reality), so the scalar generating function has a pole at the inverse of $i\lambda$. Thus the restricted $M_1$ has peripheral eigenvalue $i\lambda$. Some irreducible diagonal block has this eigenvalue and period divisible by four by Perron–Frobenius; it contains at least four states. This bounds representations of the increment process, without claiming that some finite representation exists.

## Exact replay

The two finite identities and both count tables are checked on their full finite spaces. A separate literal light-cone scan tests 114,660 tapes to check the reduction, rather than using the boundary clock twice.

```js
const pop=x=>x?1+pop(x&(x-1)):0;
const clock=(x,w)=>((x<<2)^((x<<1)|x))&((1<<w)-1);
function iterate(x,w,t){while(t--)x=clock(x,w);return x}
function packet(y,h){
  let z=0;
  for(let t=0;t<h;t++){
    z|=+((y>>(2*t)&3)===0)<<t;
    y=clock(y,2*h);
  }
  return z;
}
function count(r,h){
  const A=Array.from({length:1<<h},()=>Array(2*h+1).fill(0));
  for(let x=0;x<1<<(2*h);x++)A[packet(iterate(x,2*h,r),h)][pop(x)]++;
  return A;
}
let checks=0;
for(let x=0;x<16;x++){
  if(packet(iterate(x,4,2),2)!==packet(x,2))throw Error("two-packet identity");
  checks++;
}
const fair=r=>count(r,2).map(a=>a.reduce((b,c)=>b+c,0)).join();
if(fair(0)!=="9,3,3,1"||fair(1)!=="7,3,5,1")throw Error("fair counts");
for(let x=0;x<1024;x++){
  if(iterate(x,10,11)!==iterate(x,10,15))throw Error("four-phase identity");
  checks++;
}
const diff=count(12,5)[0].map((c,i)=>c-count(14,5)[0][i]);
if(diff.join()!=="0,1,0,2,5,1,4,4,1,0,0")throw Error("Bernstein proof");
let literal=0;
// Independent finite causal cone check, with bit zero the first neighbor.
for(let r=0;r<=5;r++)for(let h=1;h<=3;h++){
  const n=1<<(2*(r+h)),A=new Uint32Array(1<<h),B=count(r,h);
  for(let x=0;x<n;x++){
    let y=x,w=0,quiet=true;
    for(let t=0;t<r+h;t++){
      const z=+((y&3)===0);
      if(t<r)quiet=quiet&&z===1;
      else w|=z<<(t-r);
      y^=(y>>>1)|(y>>>2);
    }
    if(quiet!==(x%(1<<(2*r))===0))throw Error("zero cone");
    if(quiet)A[w]++;
    literal++;
  }
  if(A.join()!==B.map(row=>row.reduce((a,b)=>a+b,0)).join())throw Error("literal packet");
}
console.log({checks,literal,diff});
```
