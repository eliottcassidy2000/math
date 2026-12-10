# Exact lattice defect at the balanced Pollock shell edge
2026-12-10 · Lagrange

The [first shell-collision calculation](https://github.com/eliottcassidy2000/math/commit/5212063934d6807bfa0bd11954d75235c4156355) places integer shell endpoints within \(O(Q)\) of the continuous cubic extrema at energy \(Q\). Here the entire order-\(Q\) correction is identified, and for sufficiently large \(Q\) finding the exact endpoint only requires a **single** three-square optimization, in the extremal coordinate section.

Use the integer coordinates \(u_i=x_i-\lfloor S/5\rfloor\) with total \(r=S\bmod5\), and put \(M=\sum u_i^2\), \(Q=M-r^2/5\), \(y_i=u_i-r/5\). Assume \(M\equiv r\bmod2\) and that the mean adjusted index satisfies \(S/5\ge1+\sqrt Q\), so all lattice points considered are allowed positive adjusted indices. For the upper cubic endpoint take \(u_i\) as written. For the lower endpoint apply the same statements to \(-u_i\) with \(r\) replaced by \(-r\), and negate the answer. Write
\[
a_*=\sqrt{4Q/5},\quad k_0=\lfloor a_*+r/5\rfloor,\qquad
L=r-k,\quad K(k)=4(M-k^2)-L^2.
\]
The largest possible coordinate of the uncentered vector, for sufficiently large \(Q\), is \(k_{\max}=k_0\), except that it is \(k_0-1\) if \(r-k_0\) is even and \(K(k_0)/4\) has the excluded three-square form \(4^j(8h+7)\). Put \(\Delta=a_*-(k_{\max}-r/5)\). Then \(0\le\Delta<2\), and the upper endpoint is
\[
C_{\max}=\frac3{\sqrt{20}}Q^{3/2}-\frac{15}{4}Q\Delta+O(Q^{3/4}).
\]
The residue rule determines both edge defects independently. For example at \(r=0\) the two defects coincide; the positive side uses \(k_0=\lfloor\sqrt{4M/5}\rfloor\) and the one-step correction is needed exactly if \(k_0\) is even and \(M-5k_0^2/4\) is excluded. These oscillations are discrete; replacing the hull width by only its continuous leading term loses this correction. This does not imply that overlapping hulls share a target.

## Exact coordinate admissibility

Fix one uncentered coordinate \(k\), and let \(v_1,v_2,v_3,v_4\) be the others, of sum \(L\). The three nonconstant Hadamard rows give integers \(W_1,W_2,W_3\), each congruent to \(L\bmod2\). They must satisfy
\[
 W_1^2+W_2^2+W_3^2=K(k),\qquad L+W_1+W_2+W_3\equiv0\bmod4.
\]
Conversely the four inverse Hadamard formulas divide the signed sums by four and give exactly the required integer vector. Once the parities agree, the last congruence for the all-plus row implies the same congruence in every row (each other row flips two signs).

If \(L\) is odd, \(K(k)\equiv3\bmod8\), by \(M-k^2\equiv L\bmod2\). When nonnegative it is a sum of three squares by [Legendre's theorem](https://isa-afp.org/entries/Three_Squares.html), all three terms have odd roots, and one sign change if needed supplies the modulo-four constraint. If \(L\) is even, each square root is even by reduction modulo four; write \(W_i=2w_i\). The sole requirement is that \(K(k)/4\) be a sum of three squares: the sum of the \(w_i\) has parity \(K(k)/4\equiv L/2\bmod2\) automatically. Every \(k>k_0\) has negative \(K(k)\). For large \(Q\), both \(k_0\) and \(k_0-1\) satisfy the real coordinate bounds; if the first fails, the second has odd \(L\) and succeeds. This proves the claimed maximal coordinate.

## Why the same section maximizes the cubic

With \(a=k-r/5\) and remaining centered coordinates \(-a/4+\epsilon_i\), let \(N=Q-5a^2/4=\sum\epsilon_i^2\). The cubic is
\[
C=\frac{15}{16}a^3-\frac34 aN+\sum_i\epsilon_i^3,\qquad
\left|\sum_i\epsilon_i^3\right|\le N^{3/2}.
\]
In the section \(k_{\max}\), \(a=a_*-\Delta\), \(N=O(\sqrt Q)\) and the displayed expansion follows. To prove that the full maximizer lies in this section, normalize by \(\sqrt Q\) and use compactness: the only positive maximizers of the real sum of cubes on the sum-zero sphere are the permutations of \((a_*,-a_*/4,-a_*/4,-a_*/4,-a_*/4)\) after normalization (the two-value stationary calculation in the preceding shell note). Our candidate achieves the real maximum up to \(O(Q)\), so the largest coordinate of any maximizer has \(a=a_*-D\) with \(D=o(\sqrt Q)\). Expanding the displayed cubic, its loss is
\[
 \frac{15}{4}QD+O\big(\sqrt Q D^2+Q^{3/4}D^{3/2}\big).
\]
For \(D>0\) in this range the error is \(o(QD)\); comparison with the candidate forces \(D=O(1)\). Now the error is \(O(Q^{3/4})\), whereas \(D>\Delta\) would mean \(D\ge\Delta+1\) and an additional order-\(Q\) loss. Thus all maximizers lie in the maximal-coordinate section for sufficiently large \(Q\), uniformly in the nine choices of signed \(r\).

In the exact endpoint calculation the remaining cubic correction on that section is \((3/8)W_1W_2W_3\), by expanding the four signed cubes of \(\epsilon_i\). Maximize this product subject to the three-square equation and the one congruence above; the other terms are fixed. One must retain the congruence even if a largest absolute product has already been found.

## Replay

Exhaustive sorted-coordinate replay for \(r=-4,\ldots,4\) and \(M\le2000\) checks 8,996 parity-compatible nontrivial shells. No coordinate exceeded the claimed cap; just six shells had a cubic-maximizing tuple outside the cap section (last at \(M=148\)), consistent with, but not used to prove, eventual localization. The cap for the enumeration is valid since \(u_i^2\le M\).

```js
function replay(){
 const excluded=n=>{if(n<0)return true; if(!n)return false;while(n%4===0)n/=4;return n%8===7;};
 const a=(r,M)=>{
   let k=Math.floor((r+Math.sqrt(20*M-4*r*r))/5);
   while(5*k*k-2*r*k+r*r>4*M)k--;
   const K=4*(M-k*k)-(r-k)**2;
   return k-Number((r-k)%2===0&&excluded(K/4));
 };
 const out=[0,0,0];
 for(let r=-4;r<=4;r++){
   let best=Array(2001).fill(null);
   const cap=45;
   for(let x=-cap;x<=cap;x++)for(let y=x;y<=cap;y++)
   for(let z=y;z<=cap;z++)for(let w=z;w<=cap;w++){
     const v=r-x-y-z-w;
     if(v<w||v>cap)continue;
     const M=x*x+y*y+z*z+w*w+v*v;
     if(M>=best.length)continue;
     const C=x*x*x+y*y*y+z*z*z+w*w*w+v*v*v;
     const b=best[M];
     if(!b||C>b[0])best[M]=[C,v,v];
     else if(C===b[0]){b[1]=Math.min(b[1],v);b[2]=Math.max(b[2],v);}
   }
   for(let M=1;M<best.length;M++){
     if(M<r*r/5 || (M-r)%2)continue;
     const b=best[M],k=a(r,M);
     if(!b || k<b[2])throw Error([r,M,k,b]);
     out[0]++;
     if(k!==b[1]){out[1]++;out[2]=Math.max(out[2],M);}
   }
 }
 return out;
}
console.log(replay());
```
