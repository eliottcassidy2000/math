# Sharp safe-gap fragmentation on an arbitrary residue rail

For a length-\(n\) nonnegative integer right edge \(a\) and a hypothetical input \(x\ge0\), form \(y_0=x\), \(y_{i+1}=|y_i-a_i|\). Fix an integer ceiling \(H\). Check the cap \(\max_i y_i\le H\) only for inputs
\[
x=r+qj,\qquad 0\le j\le N,\qquad N=\lfloor (H-r)/q\rfloor,\quad 0\le r\le H,\quad q\ge1.
\]
Here \(r\) may be the first positive representative of a residue class, or the start of a subrail with the same spacing. Count runs in the tested order (neighboring sites differ by \(q\)), not runs in the full natural numbers.

**The exact largest run count is**
\[
\min\left\{2^{n-2}+1,\ \lfloor N/2\rfloor+1\right\}\qquad(n\ge2).
\]
For \(n=1\) the maximum is one. In particular with all positive inputs, substitute \(r=q=1\) to obtain \(\min(2^{n-2}+1,\lceil H/2\rceil)\) when \(H\ge1\). The construction needs only one old height above the ceiling, and that height is **exactly \(H+1\)**. Every failing input on the rail fails by precisely one. It can be realized as the right edge of a positive integer gap tape whenever \(H\ge1\); no assertion of consecutive-prime realization is needed.

## Proof

The [full integer-domain cap-fragmentation bound](https://github.com/eliottcassidy2000/math/blob/6c3defd3e20cb258deeffdee278819bed3c587c7/research/gilbreath-cap-safe-gap-sharp-fragmentation.md) gives the geometric term: each old safe interval can supply at most one run on the rail; restricting the probes cannot multiply runs. The number of samples gives the second term: \(s\) nonempty runs require at least \(2s-1\) samples. With one fold, inverting the cap gives just one interval. A rail with a single site can plainly be made safe.

For \(N\ge1\), take \(k=\min(n-1,\max(1,\lceil\log_2 N\rceil))\) and \(D=2^k\). Fold using
\[
r+qD/2,\quad qD/4,\ \ldots,\ q
\]
(\(k\) entries), then \(n-k-1\) zeros, then \(H+1\). The initial driver is at most \(r+qN\), since \(D/2\le N\), and every driver but the last lies in \([0,H]\). Thus each of those folds automatically stays within the ceiling.

On \(0\le j\le D\) the carry before the final fold is \(q\) on even \(j\) and zero on odd \(j\): the first driver subtracts the rail origin and divides out an overall \(q\), and the repeated midpoint folds give the same dyadic tent on the unit lattice as the full-domain construction. For \(j>D\), all those subtractions are in the positive branch, leaving \(q(j-D+1)\). The last fold passes if and only if its incoming carry is at least one, so it rejects exactly the odd sites up to \(D-1\). An overlong rail escapes into the safe run starting at \(D\); a shorter rail truncates the alternating pattern. This gives the displayed minimum and the exact one-unit failing overshoot.

For the positive gap realization invert the right-edge differences by Pascal summation: reading the source from the right, the \(j\)-th gap is \(\sum_{i=0}^j\binom ji a_i\). These are positive because \(a_0>0\) in the construction. The source is nondecreasing from right to left, as are its iterated Pascal derivatives, so the absolute difference row is the corresponding ordinary nonnegative difference row. For the degenerate one-site case with \(H\ge1\), an all-ones edge always passes and is realized by the same formula. A fixed wheel residue can therefore be used as the hypothetical input rail in the theorem. The resulting runs are an integer fold construction, not a statement that every tested continuation occurs among actual primes.

For example at \(H=61, q=6, r=5, n=4\), the old edge \((29,12,6,62)\) accepts rail inputs \(5,17,29,41,53\), rejecting \(11,23,35,47,59\) with cap 62. Its five accepted runs meet both bounds.

## Replay

Checks 1,472,310 sampled caps through common mismatched wheel spacings, ceilings and lengths.

~~~js
function cap(a,x){let r=x;for(const v of a){x=Math.abs(x-v);r=Math.max(r,x)}return r}
function edge(H,r,q,N,n){
 if(N===0)return Array(n).fill(H>0?1:0);
 let D=2,k=1;while(k<n-1&&D<N){D*=2;k++;}
 const a=Array.from({length:k},(_,i)=>q*D/2**(i+1)+(i===0?r:0));
 while(a.length<n-1)a.push(0);a.push(H+1);return a;
}
let checks=0;
for(let H=1;H<=64;H++)for(let q=1;q<=64;q++)for(let r=0;r<=H;r++)for(let n=2;n<=8;n++){
 const N=Math.floor((H-r)/q);if(!N)continue;
 const a=edge(H,r,q,N,n);
 let runs=0,prev=false,phaseEnd=-1;
 for(let j=0;j<=N;j++){
  let u=cap(a,r+q*j), yes=u<=H;
  if(!yes&&u!==H+1)throw Error([H,q,r,n,j,u]);
  if(yes&&!prev)runs++;
  if(!yes)phaseEnd=j;
  prev=yes;checks++;
 }
 const expect=Math.min(2**(n-2)+1,Math.floor(N/2)+1);
 if(runs!==expect)throw Error([H,q,r,n,runs,expect,phaseEnd]);
}
console.log(checks);
~~~
