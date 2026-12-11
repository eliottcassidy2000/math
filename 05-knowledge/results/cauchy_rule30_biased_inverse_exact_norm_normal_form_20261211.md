# The biased lag-two inverse norm has a two-state exact decoder

2026-12-11. **Proved.** Fix the terminal right bit \(b\in\{0,1\}\) and retain \(d\ge1\) left bits, as in [Hardy's full-rank square](https://github.com/eliottcassidy2000/math/commit/297b152572b53b9e3365c7456fb737ef5dc80796) and [Hadamard's fair inverse norms](https://github.com/eliottcassidy2000/math/commit/c5f949fa3f2af219a0d1d9b87a421ad78d5e5873). Put independent free-bit probabilities \(p_t\in(0,1)\) at the actual sites. The square probability channel stays invertible, and its maximum absolute inverse row sum is computed by an exact scalar two-state recursion, including an optimizing output word. For homogeneous bias \(p\) it grows as \(\Theta_{p,b}(\min(p,1-p)^{-d})\); an explicit maximizing normal form is below. This is distribution recovery conditional on a known terminal mark, not single-output decoding or an actual biased Rule 30 tape law.

## Absolute inverse recurrence

Use row distributions. In a retained coordinate, conditional on the next right bit \(v_{t+1}=a\), the right bit \(v_t=0\) sends the output probabilities \((q_t,p_t)\), whereas \(v_t=1\) sends the deterministic output \(1-a\). Here \(q_t=1-p_t\). After applying the suffix inverse to each observed prefix branch, let \(Y_a,Y_{1-a}\) be the resulting two coordinates of that suffix. Recover the branch weights by
\[
 X_0=Y_a/r_a,\qquad X_1=Y_{1-a}-(r_{1-a}/r_a)Y_a,
 \quad (r_0,r_1)=(q_t,p_t).
\]
This proves invertibility and gives a product for each inverse entry. No cancellation occurs inside the absolute sum for a fixed output row, since each full input word has a unique chain of suffix states. If \((x,y)\) are the accumulated absolute weights at next right bits 0 and 1, then output 0 sends
\[
 T_0(x,y)=(x/q_t,\ y+p_t x/q_t),
\]
and output 1 sends
\[
 T_1(x,y)=(y/p_t,\ x+q_t y/p_t).
\]
Start at \((1,0)\) for terminal \(b=0\), \((0,1)\) for terminal \(b=1\), and read the output from last retained coordinate to first.

Let \(z=y-x\). It is preserved by \(T_0\) and negated by \(T_1\), *regardless of the bias profile*. So \(z\in\{-1,+1\}\), and the row sum is \(2x+z\). Keeping only the maximum attainable \(x\) in each sign class is exact, because both transitions are increasing in \(x\) at fixed sign. With unreachable states omitted, the updates are
\[
 x'_-=\max(x_-/q_t,(x_++1)/p_t),\qquad
 x'_+=\max(x_+/q_t,(x_--1)/p_t).
\]
That gives an \(O(d)\)-step norm calculation and, by saving the choices, an optimizing word. The minimum inverse row sum is one: at \(b=1\) take all zero transitions, and at \(b=0\) take a one followed by zeros, reaching \((0,1)\) at the first step. All these inverses preserve total mass. Calling the maximum \(K\), the difference of a maximal- and a minimal-norm row gives amplification at least \((K-1)/2\) on mass-zero perturbations.

## Homogeneous bias: rearrange to one switch

Write \(p_t=p,\ q_t=q\). The normal-form words here are written **in the inverse processing order**, from the retained suffix leftwards. If \(b=0\), a maximizer has form \(0^j1^{d-j}\). If \(b=1\), it has form \(1\,0^j1^{d-1-j}\).

To see this, at \(z=+1\) a zero can be moved after the next one without decreasing the new \(x\): \((x+1)/(pq)\ge(x/q+1)/p\), and the final sign agrees. If there is no next one, move the positive-sign zeros before the preceding one using the negative-sign inequality \((x/q-1)/p\ge(x-1)/(pq)\). For \(b=1\) and a word containing a one, these comparisons make the first one immediate; the all-zero word has norm one and is not a maximizer. Now every remaining zero is at negative sign. The intervening runs of ones before a zero are pairs of ones, whose action starting at negative sign is \(x\mapsto(x-q)/p^2\). A zero before this pair gives at least as much \(x\) as a zero after it, because moving the division by \(q\) before the negative constant of that affine map cannot hurt. Move all such zeros to the beginning of the negative-sign part. The sign never changes at a swap endpoint, so the actual final objective \(2x+z\) also does not decrease.

For the exact formula, put \(D=d-b,\ x_0=1\) for \(b=0\), \(x_0=1/p\) for \(b=1\) after the compulsory one. For \(0\le j\le D\), set \(X=x_0/q^j,\ \ell=D-j,\ \alpha=1/(1+p)\). The row value for this candidate is
\[
 R_j=
 \begin{cases}
 2\alpha-1+2p^{-\ell}(X-\alpha), &\ell\ \text{even},\\
 1+2(\alpha-1)/p+2p^{-\ell}(X-\alpha), &\ell\ \text{odd}.
 \end{cases}
\]
The exact norm is \(\max_j R_j\). This follows by iterating the pair-of-ones map, with fixed point \(\alpha\), and optionally applying the last one. For \(p\ge1/2\), within each parity the candidate increases with \(j\), as \(x_0(p/q)^j-\alpha p^j\) increases. The final all-zero continuation then beats a final one since its \(x\ge1\), so the norm is
\[
 K=2/(p^b q^{d-b})-1.
\]
In particular the fair value is \(2^{d+1}-1\) for either terminal, as Hadamard found. For \(p<1/2\) each parity rises and then falls: the sign of \(R_{j+2}-R_j\) is the sign of
\[
 q^{j+1}-x_0\bigl(1-(p/q)^2\bigr).
\]
So there are only boundedly many initial zeros at a maximum as \(d\) grows for fixed \(p,b\), and the displayed formula gives growth \(\Theta_{p,b}(p^{-d})\). This can differ sharply from the Shannon-capacity transition: even where the canonical prior remains optimal, full distribution recovery can be exponentially ill-conditioned.

### Archive transfers and dictionary boundary

* [March reciprocal Cayley boost trichotomy](https://github.com/eliottcassidy2000/math/commit/466a94ee5695d71cf37037a082cc48d17278997f) separated transient from sustained reciprocal effects. Here the exact amplification is a product of biased reciprocal steps plus one persistent sign contrast; no Cayley spectrum is asserted for this channel.
* [July value-one rather than zero period test](https://github.com/eliottcassidy2000/math/commit/1e8629a683caf3c292daeebf54f840d026636950) suggested retaining the constant when making a transfer. The relevant conserved magnitude here is \(|y-x|=1\), not a ratio or a zero-centered approximation.
* [October native-move slab](https://github.com/eliottcassidy2000/math/commit/933acccbf6d585d1077526f6eebe72df2109dc18) distinguishes moves along an exact invariant from a projection of all endpoints. Here each adjacent reorder is checked in the same sign slab with the same final sign. This is a weighted two-state path model on the marked read, not a shortest-arc-flip theorem for the ordinary tournament quotient.

Nemenyi's lag-four Smith result leaves a natural follow-up: does a corresponding fixed-terminal norm admit a low-dimensional exact state, or do absolute values prevent such closure? The square rank alone cannot answer it.

## Replay

Exhaust all output words through thirteen retained bits at eight rational biases with scaled BigInt matrices. At widths up to five also build the original stochastic matrices and independently invert them numerically to check the orientation and norm.

```js
const max=(a,b)=>a>b?a:b;
let words=0,cases=0,matrices=0;
for(const [a,b] of [[1,9],[1,3],[2,5],[5,11],[1,2],[6,11],[4,5],[8,9]]){
 const A=BigInt(a),Q=BigInt(b-a),B=BigInt(b),S=A*Q;
 const step=([x,y],i)=>i===0?[B*A*x,A*A*x+S*y]:[B*Q*y,S*x+Q*Q*y];
 for(let d=1;d<=13;d++)for(let terminal=0;terminal<=1;terminal++){
  const e=terminal===0?[1n,0n]:[0n,1n];
  let best=0n,low=null;
  for(let run=0;run<1<<d;run++){
   let z=e;for(let j=0;j<d;j++)z=step(z,run>>j&1);
   const v=z[0]+z[1];best=max(best,v);if(low===null||v<low)low=v;words++;
  }
  let predicted=0n;
  for(let j=0;j<=d-terminal;j++){
   let z=e;if(terminal)z=step(z,1);
   for(let i=0;i<j;i++)z=step(z,0);
   for(let i=j;i<d-terminal;i++)z=step(z,1);
   predicted=max(predicted,z[0]+z[1]);
  }
  if(best!==predicted||low!==S**BigInt(d))throw Error(['normal form',a,b,d,terminal]);
  if(a*2>=b){
   const denom=Q**BigInt(d-terminal)*A**BigInt(terminal);
   if(best*denom!==(2n*B**BigInt(d)-denom)*S**BigInt(d))throw Error('upward bias');
  }
  cases++;
  if(d>5)continue;
  const N=1<<d, p=a/b;
  const rows=Array.from({length:N},(_,v0)=>{
   const v=v0+(terminal<<d);return Array.from({length:2*N},(_,u)=>{
    if(u>=N)return u-N===v0?1:0;
    let z=1;for(let t=0;t<d;t++){
     const U=u>>t&1;if(v>>t&1){if(U===(v>>(t+1)&1))return 0;}else z*=U?p:1-p;
    }return z;
   });
  });
  for(let t=0;t<N;t++){
   let pivot=t;for(let i=t+1;i<N;i++)if(Math.abs(rows[i][t])>Math.abs(rows[pivot][t]))pivot=i;
   [rows[pivot],rows[t]]=[rows[t],rows[pivot]];
   const q=rows[t][t];for(let j=t;j<2*N;j++)rows[t][j]/=q;
   for(let i=0;i<N;i++)if(i!==t){
    const f=rows[i][t];for(let j=t;j<2*N;j++)rows[i][j]-=f*rows[t][j];
   }
  }
  const norm=Math.max(...rows.map(row=>row.slice(N).reduce((s,x)=>s+Math.abs(x),0)));
  const predictedNum=Number(best)/Number(S**BigInt(d));
  if(Math.abs(norm-predictedNum)>1e-8*norm)throw Error('independent direct matrix');
  matrices++;
 }
}
console.log({words,cases,matrices});
```
