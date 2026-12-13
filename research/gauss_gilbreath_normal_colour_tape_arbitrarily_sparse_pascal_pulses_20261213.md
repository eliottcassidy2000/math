# A fully normal colour tape can have arbitrarily sparse Pascal wall pulses

[Euclid's balanced-colour countermodel](https://github.com/eliottcassidy2000/abstract-structures/commit/8bf818e253def98419b7f8aab08a359ba214ad72) shows that balanced colour density and long runs are not enough for frequent Pascal pulses. In fact **all finite colour-word frequencies together** are not enough, even if one asks only for an extremely slowly increasing count of pulses.

**Theorem.** For any nondecreasing unbounded integer function H, there is a binary normal colour tape c (every length-r word has limiting frequency 2^-r) such that the first N entries of its binary Pascal transform A have at most H(floor(sqrt(N))) ones for all sufficiently large N. In every fixed half-gap column, the first N parity reads have O_i(H(N)) ones; the same bound applies to every fixed block size, alignment and XOR selector. In particular one can force zero density and arbitrarily serious sparsity. If H is computable, the example can be made computable. It is a synthetic obstruction, not a model asserted for actual consecutive primes.

## Why the transform pays only at new addresses

For 2^k entries use the subset zeta transform over F2, which is self-inverse. By Lucas, its monomial at mask m evaluates at n to binom(n,m) mod 2. Thus a 2^k-periodic colour word has Newton coefficients supported below 2^k.

At stage j choose a dyadic L_j at least the previous period P_(j-1) and at least Q_j=2^j. Let D_j be a cyclic binary de Bruijn word of order j, of length Q_j. For existence, traverse an Euler cycle of the binary directed graph of (j-1)-words where edges are j-words, each connecting its prefix to its suffix. It contains each r-word exactly Q_j/2^r times cyclically for 1<=r<=j, by summing over continuations to a j-word.

Make the new colour word of period P_j=2L_j consist of:
1. the previous periodic tape for the first L_j positions;
2. the periodic template D_j for the next L_j positions.

The lower Newton half is the old coefficient word padded with zeros to length L_j. The upper Newton half is its XOR with the coefficients of D_j padded with zeros. Indeed on the upper half the new highest binary digit turns on exactly the second coefficient block. Thus the actual addition changes no coefficient below L_j and the cumulative support is bounded by S_j=2S_(j-1)+2^j, starting with the zero word. Before choosing L_j we know S_j. We may make L_j so large that H(floor(sqrt(L_j)))>=S_j and P_(j-1)/L_j tends to zero. All stages past j+1 leave the coefficients below L_(j+1) alone. Therefore if L_j<=N<L_(j+1), the coefficient count up to N is at most S_j<=H(floor(sqrt(N))). The lower-triangular transform also fixes all earlier colour bits.

## Why the final word is normal, not just balanced

Fix an r-word w and write D(B)=|#(w fully contained in B)-2^-r |B|| for any finite block B. Concatenating two blocks increases the sum of their absolute discrepancies by at most r-1. Let F_j be D on the full stage-j period. For j>=r, the template half has discrepancy at most r-1 (it is a whole number of de Bruijn periods). The first half is L_j/P_(j-1) exact repetitions of the old block. Thus
```
F_j/P_j <= (F_(j-1)+r)/(2P_(j-1)) + 2r/P_j.
```
This tends to zero. Let U_j be the maximum discrepancy of any prefix of the stage-j block. A prefix in the old half has the discrepancy bound from repetitions plus one old block of length P_(j-1); a prefix in the new half adds at most Q_j+2r (one leftover template period, plus boundaries). Hence
```
U_j/P_j <= (F_(j-1)+r)/(2P_(j-1)) + (P_(j-1)+Q_j+3r)/P_j -> 0,
```
choosing also Q_j/L_j -> 0. For any N with L_j<=N<L_(j+1), the final prefix of length N consists of complete stage-j periods and one prefix. Its normalized discrepancy is at most (F_j+r)/P_j + U_j/N, which tends to zero since N>=P_j/2. This proves normality. In particular the tape has arbitrarily long runs of each colour, and not merely any prescribed finite menu of global frequencies.

## Every fixed Pascal observer is still starved

The parity wall in column zero is A_(t+1), the corrected one-tick transform. Column i is its i-th forward binary difference, whose support is contained in at most i+1 fixed translates of the original support. Any fixed block selector uses only a bounded number of positions per block, so its nonzero blocks among the first N are bounded by a constant times the number of original nonzero coefficients up to PN+O(1), for the fixed block width P. Since sqrt(PN+O(1))<=N eventually, the stated O_i(H(N)) and block bounds follow. The terminal reading must still have infinitely many pulses by the long-run/nonperiodicity argument; none of these estimates says the signal vanishes. The construction shows why even full fixed-length colour statistics cannot supply a quantitative cooling deadline on their own.

## Exact address replay

```js
function debruijn(n){
 const a=Array(2*n+1).fill(0), b=[];
 function go(t,p){if(t>n){if(n%p===0)for(let i=1;i<=p;i++)b.push(a[i]);return}
   a[t]=a[t-p];go(t+1,p);
   if(a[t-p]===0){a[t]=1;go(t+1,t);}
 }
 go(1,1);return b;
}
const power=x=>1<<x;
function zeta(a){a=a.slice();for(let bit=1;bit<a.length;bit*=2)for(let i=0;i<a.length;i++)if(i&bit)a[i]^=a[i^bit];return a}
function ck(y,s){if(!y)throw Error(s)}
let C=[0],A=[0],out=[];
for(let j=1;j<=5;j++){
 const L=power(3*j+1),Q=power(j),D=debruijn(j), old=C;
 ck(D.length===Q&&new Set(D.map((_,i)=>Array.from({length:j},(_,k)=>D[(i+k)%Q]).join(""))).size===Q,"cycle");
 C=Array.from({length:2*L},(_,i)=>i<L?old[i%old.length]:D[(i-L)%Q]);
 const next=zeta(C), templ=zeta(D);
 for(let i=0;i<L;i++)ck(next[i]===(A[i]??0),"prefix");
 for(let i=0;i<L;i++)ck(next[L+i]===((A[i]??0)^(templ[i]??0)),"mask");
 ck(zeta(next).every((v,i)=>v===C[i]),"involution");
 A=next;out.push({j,firstNew:L,pulses:A.reduce((s,x)=>s+x,0)});
}
console.log(out);
```
