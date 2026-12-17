# One triple probe makes the 64-grid continuation bank unimodular

The [16-read pivot bank](https://github.com/eliottcassidy2000/math/blob/0295331a78cdacbf1481a920bbc5b74bcb9ccb39/research/lonely-runner-pivot-continuation-tensor-no-dyadic-smith-loss.md) loses no binary precision but has two nonunit factors 17,17 on the 64-grid. This defect has a sharp degree threshold:

* The entire degree-at-most-two bank of physical continuation counts has rank **15 modulo 17**, no matter how many pairs are read.
* There is a **16-read unimodular bank** consisting of singleton and pair counts, the empty count, and only one triple count. It recovers every integer phase vector over every modulus with no loss, and 16 reads is minimal for arbitrary linear recovery.

Specifically, keep the original pivot bank except replace the singleton at odd part 1 by the triple at odd parts (1,3,5), and replace the singleton at 49 by the pair (3,5). The odd part is u in speed 4u. These are two substitutions, not extra reads.

## The mode no pair can see

Write f_u=2A_u−1. The unique opposite-phase involution sends f_u to −f_u. At 17, 2 is a unit and projection on the odd sector is well-defined. The odd part of any singleton and of any pair belongs to the span of the f_u: for a pair the only odd terms in (1+f_u)(1+f_v) are f_u+f_v. The negacyclic sign block has determinant of absolute value 2^7·17, by the prior split or direct computation, so its mod-17 rank is exactly 7. Equivalently its symbol

    -1-X+X²-X³-X⁴-X⁵-X⁶+X⁷

vanishes at the unique root 11 among the roots of X^8+1 over F_17. Every degree-two bank is therefore missing at least one of the eight odd modes, giving rank at most 7+8=15. The explicit repaired bank below gives 15 independent degree-two rows by removing its single triple, so the bound is exact. A triple can bring an odd cubic term, which no pair has.

## A physical bank, not a coded linear read

Use phase columns 1,3,…,31 (odd classes modulo sign). In the original bank, the rows are the empty test, singleton (1), then for each u in (5,25,61,49,53,9,45), singleton (u) followed by pair (1,u). Its determinant in this ordering is −289. Apply the two replacements prescribed above in their original row positions. The new determinant is −1. In particular the matrix has an integer inverse; no loss of a 17-digit or a binary digit. Sixteen is a lower bound even modulo two, because each read there is one scalar linear observation of sixteen arbitrary phase coordinates.

```js
const N=64,U=Array.from({length:16},(_,i)=>2*i+1),P=[1];
for(let i=1;i<8;i++)P.push(P.at(-1)*5%64);
const row=L=>U.map(r=>L.every(u=>{const z=u*r%64;return z>16&&z<48;})?1:0);
const tags=[[],[1],...P.slice(1).flatMap(u=>[[u],[1,u]])];
const M=tags.map(row);
function det(A){A=A.map(r=>r.map(BigInt));let d=1n,s=1n;for(let k=0;k+1<A.length;k++){let i=k;while(i<A.length&&!A[i][k])i++;if(i===A.length)return 0n;if(i!==k){[A[i],A[k]]=[A[k],A[i]];s=-s;}let p=A[k][k];for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)A[i][j]=(p*A[i][j]-A[i][k]*A[k][j])/d;for(let i=k+1;i<A.length;i++)A[i][k]=0n;d=p;}return s*A.at(-1).at(-1);}
const B=M.slice();
B[1]=row([1,3,5]); B[8]=row([3,5]);
if(det(M)!==-289n||det(B)!==-1n)throw Error("determinant check");
```

This complements the [physical versus encoded probe budgets](https://github.com/eliottcassidy2000/math/blob/7041e14071dba5f733da3d323ff5a248ae57127f/research/lonely-runner-four-coset-seam-physical-probe-budgets.md). An exact count state can be recovered by actual guard tuples, not synthetic row combinations. It does not turn a finite grid checker into a descent across grids or settle Lonely Runner.
