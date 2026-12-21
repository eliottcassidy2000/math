# Fault-tolerant reads of the four-coordinate Chan–Pak terminal register

[Hadamard's four consecutive probes](https://github.com/eliottcassidy2000/math/blob/765d52b045cc9e72c3211d043621e2fe5add0cdd/research/hadamard-chan-pak-terminal-four-consecutive-probes.md) give the exact clean register. Here the data are the full lattice of four integer coefficients of
```
F(w)=a Q(w)+b floor(w/2)+c_(w mod 2).
```
Allowing one arbitrary wrong count takes exactly **six** reads, even with feedback. At every width n>=5, six **consecutive** reduced-chain words suffice: start at 2^(n-1)+3. At n=4, six nonconsecutive words (8,9,10,11,12,15) suffice but no block of six consecutive reduced words does. Dropping one of the six gives the sharp five-read bank for one flagged erasure. This measures recovery of the integral register, not a claim about how many registers arise from actual tail tournaments.

## Six consecutive noisy reads

Write t=floor(w/2). For three words of a fixed parity, recovery of a,b and that parity's constant is equivalent to noncollinearity of the three points (t,Q(w)). For a two-plus-two split, independence is equivalent to the two secant slopes being different. These are the only ways any four words can be selected from three of each parity.

For n>=6, write B=2^(n-1), K=2^(n-6). The values of Q(B+j)-Q(B) for j=3,4,5,6,7,8 are
```
-12K, 2-2K, 1-10K, 2-6K, -14K, 4-K.
```
The small four-bit inversion score contributes (0,2,1,2,0,4); the leading bit loses the weight of each newly marked low bit, namely 8K,4K,2K,K in order. Thus the even-lane slopes are -4K, 2+5K, 1+K/2, and the odd-lane slopes are 1+2K, -1-4K, -K. For K>=1 each triple is noncollinear and the two sets of slopes are disjoint. The exact width-five differences are (-6,1,-4,-1,-7,3) and pass the same test. Therefore any four of the six determine the register: if two registers could both explain a one-error transcript, they would agree on at least four positions, a contradiction. The replay verifies the finite width-four assertions.

## General fixed budget; a general adaptive lower bound

For t wrong reports and s erasures let d=2t+s+1. A fixed bank needs distance at least d. The Singleton bound gives at least d+3 reads, and each parity needs d reads because changing only one c changes precisely that parity. Both bounds are sharp together:
```
fixed optimum = max(d+3, 2d), allowing a suitable chain width.
```
For d=1,2,3 use the four-, five-, and six-probe banks. For d>=4, choose n>=d+4 and, in each parity e=0 or 1, take w=B+2^j+e for j=2,...,d+1. Relative to Q(B+e), their Q heights are
```
(1-e/2) 2^(j-1) - 2^(n-3-j).
```
As a function of x=2^(j-1) this is αx-2^(n-4)/x, strictly concave. Thus each parity has no collinear triple. If (a,b) is nonzero, a register difference vanishes at at most two points per parity, hence at at most four of the 2d points. If a=b=0 and the register difference is nonzero, it vanishes on at most one complete parity. Both cases give distance at least d; choosing just one parity constant nonzero attains d.

The bound d+3 applies even to adaptive integer-linear queries. Erase the first s answers. Then follow the zero transcript for 3+t further queries, and pick a nonzero integral register in the common kernel of the first three linear forms. This register has disagreed with at most t of the answers so far. If there are at most t remaining queries, answer truthfully for this nonzero register there. The whole transcript is now compatible with both the zero and nonzero registers using at most t lies each. Hence fewer than d+3 adaptive reads cannot work. In particular feedback cannot improve the five- or six-read banks. For d>=4 it leaves an adaptive gap; no general equality with fixed banks is asserted here.

```js
function Q(n,w){let z=0;for(let j=n-1;j>=0;j--)if(w>>j&1)
 for(let i=j-1;i>=0;i--)if(!(w>>i&1))z+=2**Math.max(0,j-i-2);return z;}
function det(A){if(A.length===1)return A[0][0];return A[0].reduce((z,x,j)=>z+(-1)**j*x*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);}
const comb=(a,k)=>k===0?[[]]:a.flatMap((x,i)=>comb(a.slice(i+1),k-1).map(z=>[x,...z]));
const ok=(n,a)=>comb(a,4).every(w=>det(w.map(x=>[Q(n,x),x>>1,1-(x&1),x&1]))!==0);
if(!ok(4,[8,9,10,11,12,15]))throw Error("width four witness");
for(let a=8;a<=10;a++)if(ok(4,Array.from({length:6},(_,j)=>a+j)))throw Error("width four consecutive");
for(let n=5;n<=16;n++)if(!ok(n,Array.from({length:6},(_,j)=>2**(n-1)+3+j)))throw Error("six in a row");
```
