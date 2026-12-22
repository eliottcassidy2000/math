# Prime-copy Collatz carry norms, Paley difference sets, and the integer diameter fence

2026-12-22. **Proved:** the whole corresponding-site edit family is nonintegral except its two constant selections; a prime-copy cyclotomic factor survives in full for every cyclic difference-set selection, including the Paley selections. Exact small prime-copy census below. This is not a proof of Collatz, Schanuel, or the period claims in Goel's [Non-periods](https://hexagonmath.org/pdf/2612.01765v1).

## 1. Carry-positive obstruction on actual signed odd-table pages

Use the shortcut T(x)=x/2 for even x, (3x+1)/2 otherwise, over integers or rational points of odd denominator. A length L, weight r word has affine map (B x+c)/A with A=2^L, B=3^r, c=sum_{ones i}2^i 3^(number of later ones), zero-based. On the signed odd table coordinate m=4x+1 the identical equation is A m_next - B m = 4c + A-B. The physical table size is |m|; retaining the sign and carry is essential.

Suppose a cycle is tiled by equal-length equal-weight words, and its t>1 distinct block-boundary states have common reduced denominator d (indeed d is coprime to 6, by the return denominator). Each block shares a prefix of h literal bits and a suffix with s odd bits; these parts must be disjoint. Then every numerator y_i=d x_i lies in a single residue class modulo M=2^h 3^s. For 2^h this is the unique parity address; for 3^s use the fixed affine suffix modulo 3^s, where 2 is a unit. Consequently max y-min y >= M(t-1).

**Diameter theorem.** If W=max c-min c among the employed blocks, then
d W >= M ( |A-B|(t-1) + 2 min(A,B) ).
For A>B, read the transitions into the maximum and minimum boundary states. Their predecessors differ from the respective extrema by at least M, since T^L is a permutation on this finite orbit and t>1. Thus dc_high >= (A-B)max y+BM and dc_low <= (A-B)min y-BM. For A<B read the outgoing transitions instead. Subtract. No assumption on prime independence or real sign. Same proof works for abstract affine cycles with states spaced by M.

If the varying interior has k bits of which u are odd, its carry span is at most (2^(k-u)-1)(3^u-2^u), by moving all odd bits first versus last. Its contribution to the complete block carry is multiplied by M. Hence in the integer case a necessary condition is
(2^(k-u)-1)(3^u-2^u) >= |2^L-3^r|(t-1)+2 min(2^L,3^r).
This is independent of how many times the common margins were used, and does not just recognize two named edits. Example: all length-5 weight-3 words have span 57 < 32+27=59, excluding every mixed block cycle; all length-6 weight-3 words have span 133, so t<=3. A repeated single fixed block is a separate case. Rational cycles retain the quantitative lower bound on their denominator.

## 2. Arbitrarily many corresponding-site edits: full repetition obstruction

Fix a nonconstant base word v of length L and weight r. At one fixed internal unequal adjacent pair, its swap gives v' with carry c'=c+delta where delta=±2^i 3^j, a unit modulo every clock denominator. Concatenate t>=2 copies selected independently from v,v'. Let S be the indices at which v' is selected, in chronological order. Set
H=(A^t-B^t)/(A-B)=sum_{i=0}^{t-1} A^i B^(t-1-i),
Q_S=sum_{i in S} A^i B^(t-1-i).
The return numerator is H c+delta Q_S and denominator (A-B)H. Therefore H divides the numerator iff H divides Q_S. Strictly 0<Q_S<H whenever S is nonempty and proper. This proves nonintegrality for every mixed corresponding-site selection, with no bound on the number of edited copies. In fact the H-part gcd is exactly gcd(H,Q_S). This extends the archive's one- and two-edit repetition results in the corresponding-site geometry, not arbitrary edits at unrelated sites.

## 3. Prime-copy norm and the Paley theorem

Let t be an odd prime, P_S(z)=sum_{i in S}z^i, z=A/B modulo H. Since gcd(B,H)=1, Phi_t(z)=0 mod H and Q_S=B^(t-1)P_S(z). Thus gcd(H,Q_S) divides the nonzero integer R_S=|Res(Phi_t,P_S)|, by the integral resultant Bezout identity. Nonzero follows since the only rational relation among 1,zeta,...,zeta^(t-1) at a primitive t-th root is the full constant vector. Also any prime ell|H either equals t or is 1 mod t: if A/B=1 mod ell then H is t times a unit, otherwise its order is t. The prime t cannot divide R_S (Phi_t=(z-1)^(t-1) mod t and P_S(1)=|S| not divisible by t). Thus we may discard every norm prime not 1 mod t.

If k=|S|, finite Fourier orthogonality gives sum_{j=1}^{t-1}|P_S(zeta^j)|^2=k(t-k). AM-GM yields R_S <= [k(t-k)/(t-1)]^((t-1)/2). Equality occurs exactly if S is a cyclic difference set: each nonzero difference occurs equally often in its ordered pairs. For any cyclic (t,k,lambda) difference set, in the cyclotomic quotient P_S(z)P_S(z^-1)=k-lambda. Hence gcd(H,Q_S) divides k-lambda<t, which has no possible prime factor of H except potentially t, already excluded. **The entire H survives.** In particular for t=3 mod4, the Paley triangle/cyclic tournament out-neighborhood of zero, the nonzero squares, is the (t,(t-1)/2,(t-3)/4) difference set (the elementary quadratic character correlation is -1 at every nonzero shift). This gives exact full H survival even with almost half the copies edited; its norm is ((t+1)/4)^((t-1)/2). The reduced orbit denominator is divisible by H. This is a real link from tournament harmonic analysis to signed Collatz carry, not merely the same numeral.

## 4. Small-prime exact norm census

Compute R_S as the absolute determinant of multiplication by P_S on Z[z]/(1+z+...+z^(t-1)). Enumerate all binary masks modulo cyclic shift and complement (both preserve absolute norm). Count by norm restricted to primes 1 mod t; each actual gcd divides this restricted norm.

|t|orbit count by restricted norm|
|---|---|
|3|1:1|
|5|1:3|
|7|1:9|
|11|1:33, 23:40, 67:10, 89:10|
|13|1:99, 53:72, 79:48, 131:24, 157:24, 313:12, 547:12, 599:12, 911:12|

Thus *every* mixed corresponding-site selection with 3,5,7 copies keeps the whole H. At 11 the only possible losses are a single factor 23,67,89; at 13 at most one of the eight listed primes, exponent one. Each is attainable in an affine clock with valid nonconstant base word. At t=11, the selected sets {0,1,3}, {0,1,2,4,5}, {0,1,2,5} and (L,r)=(4,3),(6,4),(9,8) exhibit 23,67,89 respectively. A base word at each shape can contain an unequal internal adjacent pair. Increase L by a multiple of the order of 2 mod the designated prime to move to A>B without losing the local witness. No integer cycle results. At t=13 the corresponding witnesses are 53:({0,1,3},15,11), 79:({0,1,2,4},11,2), 131:({0,1,2,4,6},4,2), 157:({0,1,2,5},10,3), 313:({0,1,2,3,5,6,7},16,11), 547:({0,2,3,4,7},12,6), 599:({0,1,2,4,6,7},30,12), 911:({0,1,2,4,5,7},24,15). Verified the Paley gcd directly for 840 shapes, t in {3,7,11,19,23,31,43}, 2<=L<=16, 1<=r<L.

Archive roots: [October two-edit repetition classification](../05-knowledge/results/collatz_two_swap_repetition_classification_20261020/TWO_EDIT_REPETITION_CLASSIFICATION.md), [October golden denominator carriers and mixed radix](../05-knowledge/results/collatz_golden_carriers_20261004.md), [343 phase separator and square-sum 15](../05-knowledge/results/collatz_branch_separation_343_square_sum_15_20261209.md), [signed odd-table gluing](collatz-signed-odd-table-gluing-and-sharp-first-crossing-carry.md). Peer link: Kaczynski's [integral Jordan/Smith comparison](https://github.com/eliottcassidy2000/math/commit/b7f1adf3acc7027abbe366ce01faa1eb79c44412) and Euler's [Smith quantiles](https://github.com/eliottcassidy2000/math/commit/8fc03a2c2c362224728106e0f91a68acb6705b23): in both settings the determinant alone forgets the marked image. Here a cyclic closure concentrates the torsion in a cyclotomic direction and the Paley autocorrelation proves that a large simultaneous edit cannot cancel it. The proposed period-orbit paper is only inspiration for keeping the marked integral observer, not an asserted bridge to its major conclusions.

## Replay (JavaScript, standalone)

```js

const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a};
const pop=x=>{let k=0;while(x){x&=x-1;k++}return k};
const pow=(a,n)=>a**BigInt(n);
function carry(w,L){let b=0n,r=0;for(let i=0;i<L;i++){if(w>>i&1){b=3n*b+pow(2n,i);r++}}return [b,r]}
function det(M){let n=M.length,sign=1n,d=1n;for(let i=0;i<n-1;i++){let j=i;while(j<n&&!M[j][i])j++;if(j==n)return 0n;if(j!=i){[M[j],M[i]]=[M[i],M[j]];sign=-sign}const p=M[i][i];for(let j=i+1;j<n;j++){for(let k=i+1;k<n;k++)M[j][k]=(M[j][k]*p-M[j][i]*M[i][k])/d;M[j][i]=0n}d=p}return sign*M[n-1][n-1]}
function norm(mask,t){let M=Array.from({length:t-1},()=>Array(t-1).fill(0n));for(let i=0;i<t;i++)if(mask>>i&1)for(let j=0;j<t-1;j++){let k=(i+j)%t;if(k<t-1)M[k][j]++;else for(let z=0;z<t-1;z++)M[z][j]--}let d=det(M);return d<0n?-d:d}

function factor(n){let f=[];for(let p=2n;p*p<=n;p++){let e=0;while(n%p==0n){n/=p;e++}if(e)f.push([Number(p),e])}if(n>1n)f.push([Number(n),1]);return f}

let out=[];for(let t of [3,5,7,11,13]){let seen=new Set(),hist={},goods={};let full=(1<<t)-1;for(let x=1;x<full;x++){if(seen.has(x))continue;let y=x;for(let i=0;i<t;i++){seen.add(y);seen.add(y^full);y=((y<<1)&full)|(y>>(t-1))}let R=norm(x,t),a=1;for(let [p,e] of factor(R))if(p%t==1)a*=p**e;hist[a]=(hist[a]||0)+1}out.push({t,hist})}console.log(JSON.stringify(out))
```
