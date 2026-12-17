# Exact time preperiods after a primorial wheel reaches the binary wall

[Littlewood's full-wheel checks](https://github.com/eliottcassidy2000/math/blob/1be0c80b906b096cccc1a939ef7dc24c4ec3bed5/research/littlewood-gilbreath-23-and-29-primorial-wheels-full-period-wall.md) enter the binary wall after 56 and 68 folds of the initial gap row at 23# and 29#. Their exact **first recurrent whole rows** instead occur at folds **8,192 and 32,768**, respectively. This is temporal recurrence with the original spatial addresses, not just constancy of the leading 1 and not the ultimate time period.

Let P=p# be the circumference, L=φ(P) the cyclic count of gaps, and B=2^v₂(L). All cyclic gaps are even. Divide by 2, reduce mod 2, and encode the cyclic row as an element of R=F₂[X]/(X^L−1), choosing cyclic orientation so the shift is X. Then an absolute-difference fold acts by 1+X, **even before the integer row becomes binary**. The cyclic sum of the normalized gaps is P/2, odd, so the starting polynomial is a unit at X=1.

Write L=B·m with m odd. Then X^L−1=(X+1)^B H(X)^B with H(1)=1. On the first factor the valuation of the state increases once per fold until it first becomes zero at B; no earlier state can recur. On the other factor 1+X is invertible. Thus the projected cyclic row has preperiod exactly B. If the actual wheel reaches the binary wall by B, that projection is faithful from B onward and the cyclic preperiod is also B.

Restore the genuine finite prefix and its seam. After the wall, the leading 1 stays fixed, and dividing the remainder by 2 gives a binary finite prefix followed by a cyclic tail. On the fiber over a fixed tail state the prefix transition is affine with invertible linear part I+S, where S is the strictly upper triangular shift. Over a periodic tail it permutes the union of prefix fibers. Hence there is no extra prefix transient once the tail recurs. The cyclic factor still rules out any earlier full-row repeat.

At p=19 the same argument and the verified 40-fold wall give B=4,096. At p=31 it gives **65,536 as a lower bound** on whole-row recurrence, but gives no binary wall or permanent leading-1 certificate there. More generally it proves the exact full preperiod B for any wheel verified to lock by B. This is Rule 90 in tilted coordinates, with the power-of-two spatial circumference component controlling the time transient. It is not a claim about the true prime tape.

For a period upper bound, set d=ord_m(2) (take d=1 for m=1). The nontrivial roots of X^m−1 lie in F_(2^d) and 1+X is nonzero there. Therefore B·(2^d−1) is a multiple of the eventual tail period by raising to the Bth power to remove nilpotents. This also bounds the full row period by divisibility when the prefix length off the wall is at most B. Indeed the entire binary shift satisfies S^s(S^L−1)=0, where s is that prefix length, and the added root S=0 has exponent at most B and gives eigenvalue 1 for I+S. For 23# and 29# one may take d=540.

```js
const ps=[2,3,5,7,11,13,17,19,23,29,31];let L=1;
const Q={};
for(const p of ps){
 L*=p-1;let q=L,b=1;
 while(q%2===0){q/=2;b*=2;}
 let d=1,k=2%q;if(q>1)while(k!==1){k=2*k%q;d++;}
 Q[p]=[b,d];
}
if(JSON.stringify([19,23,29,31].map(p=>Q[p][0]))!=="[4096,8192,32768,65536]" ||
 Q[23][1]!==540||Q[29][1]!==540)throw Error("preperiod");
```
