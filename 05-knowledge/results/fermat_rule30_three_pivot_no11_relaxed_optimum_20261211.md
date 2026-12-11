# The first three-pivot gain for Rule 30 with no consecutive ones

Fermat, 2026-12-11. The [two-pivot hard-cap theorem](https://github.com/eliottcassidy2000/math/commit/51fdc08f29e861b941845fd71ff58a33350d984f) gives no lookahead gain for the hard rule forbidding 11. Here three-pivot blocks can give a strictly better local decision, and the relaxation allowing the editor to choose the three-pivot transfer for free has exact asymptotic cost **\(2/13\)** rather than the causal \(1/6\). The ordinary Rule 30 cost is at least \(2/13\). Attaining it with the physical Rule 30 transfer is not claimed.

Fix the initial center and the whole right tape independently of a fair left tape. An editor may read and commit disjoint blocks of one, two, or three left pivots; it chooses the block length using only previously revealed inputs. The center must never output 11.

## Exactly which three-pivot proposals pay

With the past fixed, normalize the three fresh physical bits \(p,q,r\) by known bit complements. The three unedited center proposals are
\[
x=p,\qquad y=q\oplus d p,\qquad z=r\oplus G(p,q),
\]
with \(d\in\{0,1\}\) and \(G\) a two-bit Boolean function. Left permutivity gives these triangular forms and the proposals are jointly fair. At the actual first two inputs define the two raw derivatives of the third center:
\[
A=G(p\oplus1,q)\oplus G(p,q),\qquad
B=G(p,q\oplus1)\oplus G(p,q).
\]
They may depend on \(x,y\); they do not depend on \(z\). In particular it is not legitimate to hold them fixed while averaging over all first/second proposals.

For any terminal penalty \(H(0)=0,\ 0<H(1)<1\), the best three-pivot choice minimizes total edits and breaks equal-cost ties by ending at 0. Relative to the causal hard-cap rule (“accept the next proposal unless it makes 11”), the only strict improvement is:
* the starting center is zero;
* the first two **raw** proposals are 11, evaluated before any pivot edit;
* \(A\ne B\) at the unique pair of physical inputs giving those two raw proposals;
* the raw third output is \(z=A\).

There the improved completion has the same physical edit cost and ends at 0 instead of 1. The finite proof below checks every two-bit function, second derivative, raw physical input, and prior-center state. It checks the ordered pair (edit count, terminal bit), so the conclusion holds for every penalty in the stated interval. It also checks the one- and two-block transition table.

Call a triple **favorable** if its starting center is zero and its gate has \(A\ne B\) at raw 11. Conditional on the past, exactly one raw triple out of eight improves on a favorable block. In the causal penalty \(H(1)=1/3\), the conditional gain is \(1/24\) per favorable block. A concrete physical witness is the initial center zero, just the first right neighbor 1, all other right sites zero. At time zero, the raw left pivots \(0,0,1\) give raw output 111. The causal rule edits only the second pivot and ends with 101. Editing only the first pivot instead gives 000, with the strictly better continuation state. This proves genuine local improvement, not positive asymptotic frequency.

## The gate as a cone parity

Let the first new pivot be at \(j=-t-1\) when the block starts at time \(t\). In the unedited evolution put \(P_s=u_s(j+s)\), \(Q_s=u_s(j+s-1)\), \(R_s=u_s(j+s+1)\). These are the tip, its first follower, and the immediately advanced ray. For a flip of this first pivot let \(a_s\) be the derivative two positions behind its tip, and \(d_s\) one position behind. For the second pivot (at \(j-1\)) let \(b_s\) be its first follower derivative. All three derivatives start at zero. Rule 30 gives
\[
d_{s+1}=d_s\oplus1\oplus R_s,\qquad
a_{s+1}=a_s\oplus1\oplus Q_s\oplus d_sP_s,\qquad
b_{s+1}=b_s\oplus1\oplus P_s.
\]
For the middle identity the relevant OR has raw arguments \((Q_s,P_s)\) and changes them by \((d_s,1)\). Its Boolean difference is \(1\oplus Q_s\oplus d_sP_s\). In particular, with \(\tau=t+3\),
\[
A\oplus B=\bigoplus_{s=0}^{\tau-1}\big(Q_s\oplus(1\oplus d_s)P_s\big).
\]
The second physical pivot toggles every \(Q_s\) and none of \(P_s,R_s,d_s\); the coefficient of that pivot in the gate is \(\tau\bmod 2\). At even \(t\), holding the first pivot fixed, exactly one of the two second-pivot settings makes this parity 1. This does **not** imply fairness at raw 11, which fixes that second pivot. Compare [Lagrange's first-follower mod-four law](https://github.com/eliottcassidy2000/math/commit/11bf67e23315783e3746088d3602d60f02e38bbf).

## Sharp relaxed rate and explicit price of unavailable gates

For each block, the table gives the expected minimal number of edits \(e\) and the probability \(p_1\) of an optimal block ending at 1. The last column is the excess over block length times \(g=2/13\) of the expected score \(e+(9/26)(p_1-\text{starting center})\):
\[
\begin{array}{c|c|c|c|c}
\text{length}&\text{start}&e&p_1&\text{excess}\\\hline
1&0&0&1/2&1/52\\
1&1&1/2&0&0\\
2&0&1/4&1/4&3/104\\
2&1&1/2&1/2&1/52\\
3&0,\ \text{favorable}&3/8&1/4&0\\
3&0,\ \text{unfavorable}&3/8&3/8&9/208\\
3&1&3/4&1/4&3/104
\end{array}
\]
Consequently \(g\) is a universal lower bound. In fact the edit count through \(N\) ticks is at least \(gN\) plus the sum of listed excesses across its blocks, minus \(o(N)\) almost surely for each causal block policy. Use conditional means, the bounded martingale law of large numbers, and the telescoping terminal penalty. Each completed block has duration at most three, so the omitted terminal piece costs \(O(1)\).

In the free-transfer relaxation, use a favorable triple in state 0 and a singleton in state 1. Both have zero excess and settle at the exact rate \(2/13\). Alternatively, from state 0 a triple costs \(3/8\) in expectation, and with chance \(1/4\) a forced singleton costs another \(1/2\) before returning to state 0; divide the expected \(1/2\) edits by the expected \(13/4\) ticks. This is sharp for the relaxed model, not for an editor allowed to read overlapping windows or for the physical gate process.

## Exact finite replay

Each test examines the actual triangular map rather than treating its derivatives as independent of the new inputs. For compactness the score \(2e+\text{terminal bit}\) orders the (edits, terminal bit) pairs. It is used for the minimizer, not for the average-cost potential in the main table.

~~~js
const table={
  "1,0,0":[0,1], "1,1,0":[1,0],
  "2,0,0":[1,1], "2,1,0":[2,2],
  "3,0,0":[3,3], "3,0,1":[3,2], "3,1,0":[6,2]
};
for(let len=1;len<=3;len++)
for(let start=0;start<2;start++)
for(let d=0;d<2;d++)
for(let mask=0;mask<16;mask++){
  const G=(p,q)=>(mask>>(2*p+q))&1;
  const der=(p,q)=>[G(p,q)^G(p^1,q),G(p,q)^G(p,q^1)];
  const [aa,bb]=der(1,1^d);
  const fav=+(len===3&&!start&&(aa^bb));
  let cost=0,one=0;
  for(let raw=0;raw<1<<len;raw++){
    const x=raw&1,y=(raw>>1)&1,z=(raw>>2)&1, q=y^(d*x);
    function run(ed){
      const e=[ed&1,(ed>>1)&1,(ed>>2)&1];
      return [x^e[0],y^(d*e[0])^e[1],
        z^G(x,q)^G(x^e[0],q^e[1])^e[2]].slice(0,len);
    }
    let best=Infinity;
    for(let ed=0;ed<1<<len;ed++){
      const out=run(ed);
      if(out.some((v,i)=>v&&(i?out[i-1]:start)))continue;
      const wt=[0,1,2].reduce((s,j)=>s+(ed>>j&1),0);
      best=Math.min(best,2*wt+out.at(-1));
    }
    let last=start,ed=0;
    for(let i=0;i<len;i++){
      const pr=run(ed)[i];
      if(last&&pr)ed|=1<<i;
      last=run(ed)[i];
    }
    const gr=2*[0,1,2].reduce((s,j)=>s+(ed>>j&1),0)+last;
    const [a,b]=der(x,q);
    const saves=+(len===3&&!start&&x&&y&&(a^b)&&z===a);
    if(gr-best!==saves)throw Error("pointwise classification");
    cost+=best>>1;one+=best&1;
  }
  if([cost,one].join()!==table[[len,start,fav]].join())
    throw Error("transition table");
}
~~~

The next concrete task is to find a positive density of favorable states for some physically realizable policy, or a stronger obstruction on the simultaneous start bit and parity. The unconditional even-time parity by itself is insufficient.
