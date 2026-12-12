# Exact minimax Gilbreath strip drives at near-dyadic widths

**Controlled one-height strip theorem.** This is a closed-form non-dyadic family inside [Erdős's all-horizon Pascal recurrence](https://github.com/eliottcassidy2000/math/commit/90866d516ddc488b8e0645f695ca2cf1ae3d4da0), extending [Heraclitus's dyadic formula](https://github.com/eliottcassidy2000/math/commit/4570da512d20577edfa9ed2a2d76d339b25b451a). No assumption about a controllable drive on consecutive primes is made.

Let \(Q\) and \(d\) be powers of two with \(1\le d<Q\), and let the total strip width be \(F=Q-d+1\). The leftmost site starts at \(M\ge2\); all \(F-1\) interior cells are arbitrary unknown bits. The right-edge drive is chosen before seeing those cells. Write \(M-1=sQ+k,\ 1\le k\le Q\). The exact time to make every such strip binary is
\[
N_*=
\begin{cases}
(2s+1)Q-d+k,&k\le d,\\
(2s+1)Q+k,&k>d .
\end{cases}
\]
For instance, width 7 and height 11 take 24 updates; the constant-one drive needs 40 in the worst case by [Nemenyi's mask count](https://github.com/eliottcassidy2000/math/commit/1c88fe1402797cb69c752e407584ab91325cf38a). There are \(d\) minimax capacity steps immediately before the odd-period boundary, not just the single dyadic bonus.

## Exact product decomposition

Let \(C(N,K)\) be the code spanned by the first \(K\) Lucas/Pascal columns over the first \(N\) port times. The prior strip reduction gives the least \(N\) at which its covering radius reaches \(M-1\), for \(K=F-1\): each port one lowers the maximum by one, and the drive can prescribe any coset by triangular inversion after its initial delay.

More generally whenever \(K=dr\) and \(d\) is a power of two, organize times into the \(d\) residues modulo \(d\), with \(N_i\) samples in residue \(i\). Then \(C(N,K)\) is the Cartesian product of the \(C(N_i,r)\), under the corresponding coordinate permutation. To prove it, write both the time and the column index in low and high bits. Lucas's rule factors each column. The low-bit columns form the entire \(d\)-dimensional space by an invertible Pascal matrix, and the high-bit columns have indices \(0,\ldots,r-1\), independent of the low index. Thus the coefficients on different residues can be chosen independently. The Hamming covering radii add, because both minimizing codewords and maximizing target words factor.

In our family \(r=Q/d-1\), so each group of time residues is an independent even-weight code on \(Q/d\) repeating coordinates. Its radius is the sum of floors of half the lane lengths, plus one if all of those lengths are odd, by the dyadic parity calculation. In detail, if at least one lane is even, a balanced target attains the sum of floors and an imposed parity change cannot improve it: any strictly imbalanced even lane spends at least as much in its imbalance as the added parity correction can recover, after rounding the other lanes by their parities. If all lanes are odd, the target can have unit imbalances with odd majority parity, giving the extra one. This parity condition also directly constructs an optimal drive via the fastest-path inverse.

## Reading the radius clock

For \(N=2sQ+x,\ 0\le x\le Q\), all lanes start even. Only the last \(d\) readings of this period finish the groups, one at a time. The baseline stays \(sQ\); the radius is \(sQ+\max(0,x-Q+d)\).

For \(N=(2s+1)Q+x,\ 0\le x\le Q\), all groups start with all odd lane counts. The first \(d\) added readings hit and remove the bonus from each group exactly once, while every added reading pays one into the baseline. The radius is \(sQ+\max(d,x)\). Invert those two formulas to get the displayed time. In particular, the constant-drive worst case already attains the optimum for \(M-1\le d\), because the first \(d\) masks containing \(Q-d=F-1\) are consecutive starting at \(Q-d\). It cannot simply be extrapolated to larger height.

## Three archive draws

- [Marked wild-break Schur census](https://github.com/eliottcassidy2000/math/commit/5edfbefcd30a34b74f2801ce4086b352956c963b): use invertible local changes of coordinates to separate otherwise coupled choices; the actual splitting here is the low-bit Pascal matrix.
- [Zeckendorf/Jacobsthal path language](https://github.com/eliottcassidy2000/math/commit/5466c209e2ae298bd31deab02b4abd5325ca26dc): a small constraint language can replace a much larger register description. Here it is one XOR constraint per independently repeating group, not Fibonacci nonadjacency.
- [Tournament coefficient orbit counts](https://github.com/eliottcassidy2000/math/commit/2cc5574f2534af84577e5dad83189a2a6fb68f38): count within each class before trying to infer a global invariant. The strip version groups by time residues, but uses an exact Cartesian product rather than merely equisized orbits.

Exact replay: 190 width/horizon cases, comparing the formula to a full Hamming-cube distance transform on the literal Pascal code.

```js
let cases=0;
for(const Q of [2,4,8,16])for(let d=1;d<Q;d*=2){
 const F=Q-d+1;
 for(let N=0;N<=18;N++){
  const basis=Array.from({length:Math.min(F-1,N)},(_,j)=>{
   let v=0;for(let t=0;t<N;t++)if((t&j)===j)v|=1<<t;return v;
  });
  const C=[0];for(const v of basis)for(const w of C.slice())C.push(w^v);
  const D=new Uint8Array(1<<N).fill(N+1);for(const w of C)D[w]=0;
  for(let j=0;j<N;j++)for(let i=0;i<D.length;i++)if(!(i&(1<<j))){
   const u=i+(1<<j),a=D[i],b=D[u];D[i]=Math.min(a,b+1);D[u]=Math.min(b,a+1);
  }
  let got=0;for(const x of D)got=Math.max(got,x);
  const L=Math.floor(N/Q),r=N%Q,s=Math.floor(L/2);
  const expected=s*Q+(L%2?Math.max(d,r):Math.max(0,r-Q+d));
  if(got!==expected)throw Error([Q,d,N,got,expected]);
  cases++;
 }
}
return cases;
```
