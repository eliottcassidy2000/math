# The exact Pascal clock for periodic Gilbreath tails

**Finite/periodic theorem, not a proof for consecutive primes.** [Hardy's dyadic comparison ranks](https://github.com/eliottcassidy2000/math/commit/88c6a88b446d7813d6d84a2aa18496134e0e9a67) and [Ramanujan's periodic strip absorption](https://github.com/eliottcassidy2000/math/commit/d12edbfc61bc288625e215d7f77e2aa52497ef61) fit together if one keeps a separate clock and phase mask. This gives the exact universal return period, sharp phase-resolved lower bounds on weight and upper bounds on zero runs, and explicit examples in which the weight grows linearly but every ordinary flattening rank stays bounded.

## The clock is the order of translated roots of unity

Let \(q=2^a\), \(h>1\) odd, and \(v\) a binary word repeated with period \(qh\) (not necessarily its least period). Write \(B=P v\) for the right-edge parity trace: \(B_i=\sum_{j\subseteq i}v_j\) in \(\mathbb F_2\). Equivalently \(B_i=[(I+S)^iv]_0\), where \(S\) shifts the periodic word.

Define
\[
T_h=\operatorname{lcm}_{\zeta^h=1,\ \zeta\ne1}\operatorname{ord}(1+\zeta)
\]
in \(\overline{\mathbb F}_2\). After discarding the first \(q\) readings, the universal least period (least period valid for *every* word) is \(qT_h\). Also \(T_h\mid h\) **if and only if** \(h=2^k-1\) for some \(k\). For example \(T_3=3,\ T_5=15,\ T_7=7\). Always \(T_h\mid 2^{\operatorname{ord}_h(2)}-1\).

Indeed the cyclic shift has minimal polynomial \((X^h-1)^q\) (a coordinate vector is cyclic); after substituting \(D=I+S\), the eigenvalue zero has one length-\(q\) block, and every nonzero translated root has one length-\(q\) block. The zero block dies at depth \(q\). On each surviving block the odd period is the corresponding field order and the unipotent order is \(q\), since in characteristic two \((I+N)^{2^j}=I+N^{2^j}\). Passing from board to scalar port does not shorten the universal period: if the difference of two board states has every future reading zero, evaluating all powers \(S^j=(I+D)^j\) at that port shows that difference has every spatial coordinate zero.

For the stability criterion, \(T_h\mid h\) makes \(U=\{0\}\cup\mu_h\) stable under translation by 1. Multiplicative closure then gives \(a+b=a(1+b/a)\in U\) for \(a\ne0\), so \(U\) is a field. Conversely, in a field with \(2^k\) elements the nonzero group has order \(h=2^k-1\) and translation preserves the nonzero nonidentity elements. For \(h=5\), \(T_h\) divides 15, cannot divide 5, and cannot divide 3 because the four distinct translated roots cannot all fit into the three cube roots. The exceptional case \(h=1\) is wholly nilpotent.

## A sharp \(q\)-lane phase certificate when \(h=2^k-1\)

For each \(i<q\), form the short word
\[
w_i(j)=\bigoplus_{t\subseteq i} v_{t+qj},\qquad j\bmod h.
\]
Lucas's factorization gives \(B_{i+qj}=(P w_i)_j\). In these \(q\) lanes, discard the first reading \(j=0\). Each ensuing period of length \(h\) is an **arbitrary even-weight word**. The lane is identically zero exactly when \(w_i\) is constant.

To see the even check, for any surviving eigenvalue \(\lambda\ne1\) with \(\lambda^h=1\), the sum of its \(h\) consecutive powers is zero. The eigenvalue zero has already died. If a whole lane period is zero then the whole nonzero-eigenvalue component of \(w_i\) is zero (the port observability argument above); thus \(w_i\) is constant. The map on \(h\)-bit words has kernel dimension one, equal to the codimension of the even-weight subspace. Finally the transformation from the raw residue lanes to the \(w_i\) is the invertible \(q\)-point Pascal transform, so these choices are independent across lanes.

If \(K\) lanes are active, each complete \(qh\)-block past depth \(q\) has at least \(2K\) ones, and the exact weight is the sum of the \(q\) lane weights. Both facts are mechanically computable from just the period. The lower bound is sharp by choosing two marks in each active lane. More precisely let \(g\) be the longest circular run of inactive lanes in \(0,\ldots,q-1\), with \(K>0\). The sharp maximum zero-run length over words with that activity mask, after depth \(q\), is
\[
q(h-2)+g.
\]
A candidate all-zero interval can use at most \(h-2\) positions in any active lane; beyond \(q(h-2)\) its extra positions must lie in consecutive inactive lanes. Conversely, place the extra positions in a longest such run and choose two marks outside the interval in each active lane. This complements the recurrence-degree bound in the strip theorem, especially when all phases are active.

## Rank can miss the entire linear gain

For a finite prefix of a periodic input, any partition of dyadic index bits into row and column bits writes the index as \(a+b\). The raw entry is \(v_{a+b\bmod qh}\), so any binary flattening has at most \(qh\) distinct rows and rank at most \(qh\). Adding \(s\) fixed slice bits gives sum of ranks at most \(qh\,2^s\): after the partial Pascal transform each row still depends on \(a\) only by its residue. But the period-three input \(100100\cdots\) has trace \(1\) followed by \(110110\cdots\), giving weight \(2m/3+O(1)\) in a length-\(m\) prefix. The phase certificate thus recovers a linear margin which fixed-slice rank cannot see. Rather than replace rank, take the larger of the independently certified lower bounds.

Once the remaining integer suffix folds are certified, either bound substitutes for parity weight in the next-gap test. No periodicity of actual consecutive primes is assumed. Erdős's Shiu-annulus argument instead extracts sparse unbounded support directly from the primes, and this periodic result does not upgrade it to a prime-gap bound.

## Three archived mechanisms

- [998001 carry clock](https://github.com/eliottcassidy2000/math/commit/40aaa6ec4e78d541b0fec28366e03f4ca14facd0): distinguish the visible output from the hidden state that carries into the next block. Here the first lane reading is the hidden transient; the recurrent phase code deliberately drops it.
- [Signed trefoil peripheral orbits](https://github.com/eliottcassidy2000/math/commit/1bd51c1d62a5fd429e59fb92281064d518390d0a): a signed lift can double an unsigned orbit. Here the exact lift is by \(q\), proved by the nilpotent block length rather than guessed from the residue clock.
- [Pure-A Niemeier divisor charts](https://github.com/eliottcassidy2000/math/commit/a7c9075f03180a8e7f1127282a0993a6291f5aa4): organizing modes by a divisor is different from reading the total coefficient. Here eigenvalue orders and their least common multiple determine *when* a trace returns, while the even lane checks determine *how much* it contributes.

Exact replay checks 5,352 full periodic words, for \((h,q)=(3,1),(3,2),(3,4),(7,1),(5,1),(5,2)\), including minimal universal period and even-lane assertions.

```js
function zeta(a){a=a.slice();for(let d=1;d<a.length;d*=2)for(let j=0;j<a.length;j++)if(j&d)a[j]^=a[j-d];return a;}
let count=0;
for(const [h,q,clock] of [[3,1,3],[3,2,3],[3,4,3],[7,1,7],[5,1,15],[5,2,15]]){
 let divisorOK=new Set(Array.from({length:q*clock},(_,i)=>i+1).filter(d=>(q*clock)%d===0));
 for(let u=0;u<2**(q*h);u++){
  const v=Array.from({length:q*(2*clock+1)},(_,i)=>(u>>(i%(q*h)))&1),b=zeta(v);
  for(let i=q;i+q*clock<b.length;i++)if(b[i]!==b[i+q*clock])throw Error('period');
  for(const d of [...divisorOK])if(b.some((v,i)=>i>=q&&i+d<b.length&&v!==b[i+d]))divisorOK.delete(d);
  if(clock===h)for(let i=0;i<q;i++){
   const w=Array.from({length:h},(_,j)=>{let a=0;for(let t=0;t<q;t++)if((t&i)===t)a^=v[t+q*j];return a;});
   const k=Array.from({length:h},(_,j)=>b[i+q*(j+1)]).reduce((s,t)=>s+t,0);
   if(k%2||(k===0)!==w.every(x=>x===w[0]))throw Error('readout');
  }
  count++;
 }
 if(Math.min(...divisorOK)!==q*clock)throw Error('minimal');
}
return count;
```
