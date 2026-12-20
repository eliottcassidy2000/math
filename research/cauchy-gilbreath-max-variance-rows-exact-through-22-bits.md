# The highest-variance binary Pascal rows through 22 bits

Extend [Hardy's leading variance and stability law](https://github.com/eliottcassidy2000/math/blob/c4bf9d261b482aa96168485b6c594965a1169fe5/research/hardy-gilbreath-carry-extremal-row-variance-stability.md) by exact comparison of every row below 2^22. At every length 5 through 22 the unique winner has an alternating interior with a repeated zero at the high end, and a second repeated zero at the low end for even lengths:
```
odd k=3+2m:   100(10)^m
even k=4+2m:  100(10)^m0.
```
The short odd member at k=3 wins as well; k=4 is instead 1000. The words are written high bit first. Thus simply alternating all the way is not the finite optimum in this range. The infinite maximizing claim is not made.

| k | winning row | bit word | count | first raw total | second raw total |
|---:|---:|---|---:|---:|---:|
| 1 | 1 | `1` | 2 | 0 | 0 |
| 2 | 2 | `10` | 3 | 1 | 1 |
| 3 | 4 | `100` | 5 | 5 | 9 |
| 4 | 8 | `1000` | 9 | 17 | 45 |
| 5 | 18 | `10010` | 19 | 36 | 106 |
| 6 | 36 | `100100` | 37 | 106 | 404 |
| 7 | 74 | `1001010` | 75 | 215 | 865 |
| 8 | 148 | `10010100` | 149 | 575 | 2817 |
| 9 | 298 | `100101010` | 299 | 1154 | 5846 |
| 10 | 596 | `1001010100` | 597 | 2900 | 17272 |
| 11 | 1194 | `10010101010` | 1195 | 5805 | 35361 |
| 12 | 2388 | `100101010100` | 2389 | 13993 | 97881 |
| 13 | 4778 | `1001010101010` | 4779 | 27992 | 198978 |
| 14 | 9556 | `10010101010100` | 9557 | 65534 | 525796 |
| 15 | 19114 | `100101010101010` | 19115 | 131075 | 1064377 |
| 16 | 38228 | `1001010101010100` | 38229 | 300371 | 2716697 |
| 17 | 76458 | `10010101010101010` | 76459 | 600750 | 5484422 |
| 18 | 152916 | `100101010101010100` | 152917 | 1354408 | 13626616 |
| 19 | 305834 | `1001010101010101010` | 305835 | 2708825 | 27457193 |
| 20 | 611668 | `10010101010101010100` | 611669 | 6029309 | 66769025 |
| 21 | 1223338 | `100101010101010101010` | 1223339 | 12058628 | 134353698 |
| 22 | 2446676 | `1001010101010101010100` | 2446677 | 26563922 | 321019572 |

## Exact recurrence and boundary correction

Let D=d/dt at t=0 with fugacity z=e^t. In low-to-high order the two transfer matrices are W_0=[[1,z],[0,2z]], W_1=[[2,0],[1,z]]. The row polynomial is their product's 00 entry: each valid subtraction starts and ends with no borrow, and each outgoing borrow contributes one z. Its first two D derivatives are the raw first and second totals. The census uses these moment recurrences on the full binary tree and compares (count × second − first²)/count² by BigInt cross multiplication, so neither rounding nor any near-tie tolerance decides the winner.

For the displayed family, the PGF before normalization is e P^m u, with P=W_0 W_1, u=W_0²W_1 e_0^t and e=e_0 or e_0 W_0 according to parity. The eigenvalues of P satisfy trace 2+z+2z² and determinant 4z². At z=1 the dominant eigenvalue is 4, the other 1, and D² log λ=4/3. The dominant prefactor is B=(G_1−ηG_0)/(λ−η), where η is the small eigenvalue and G_j=e P^j u. Differentiating at z=1 gives the following exact triples:
```
(B, DB, D²B) odd  = (14/3, 4, 176/27)
(B, DB, D²B) even = (28/3, 52/3, 1204/27).
```
Hence D² log B is 292/441 on odd k and 586/441 on even k. As the second eigenvalue contributes O(m²4^−m) to the log curvature, the variance of **this family** is
```
2k/3 − 590/441 + O(k² 2^−k)
```
for either parity. The boundary defect constant is the same even though the two words have different low-bit endings.

## Replay

```javascript
const scan = K=>{const top=Array(K+1).fill(null);function rec(k,M,n0,n1,s0,s1,t0,t1){if(k>0&&(M>=2**(k-1))){const N=BigInt(n0),A=BigInt(t0)*N-BigInt(s0)**2n,D=N*N,b=top[k];if(!b||A*b.D>b.A*D)top[k]={M,n0,s0,t0,A,D,ties:1};else if(A*b.D===b.A*D)b.ties++}
if(k===K)return;
rec(k+1,M,n0,n0+2*n1,s0,s0+n0+2*(s1+n1),t0,t0+2*s0+n0+2*(t1+2*s1+n1));
rec(k+1,M+2**k,2*n0+n1,n1,2*s0+s1,s1+n1,2*t0+t1,t1+2*s1+n1);}
rec(0,0,1,0,0,0,0,0);return top.slice(1).map(({M,n0,s0,t0,ties},i)=>[i+1,M,M.toString(2),n0,s0,t0,ties]);};
console.log(JSON.stringify(scan(22)));
```
The counts and moment sums in this range are bounded by 2^22·22², so the moment recurrences are exact as ordinary integer-valued JavaScript numbers. The rational comparisons use BigInt. This result concerns the Pascal register, not prime-gap behavior.
