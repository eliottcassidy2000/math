# Sharp ninth-ternary-digit prime cutoffs through five bad Pell-square reads

The [eighth-digit sharp prime cutoff](https://github.com/eliottcassidy2000/math/blob/3dffde0e21c6a5c159d606aca09ab19987c079dc/research/collatz-ternary-mark-one-error-sharp-prime-cutoff.md) used competing reflection centers. For the next digit, requiring recovery of e mod 3^9=19683 within the initial lane e≡1 mod 3, the first three high-precision rows are individually injective on that digit. Later two potential reflections do occur, but disagree on the same 19683 address. In the model of distinct rational prime square reports with no trusted high-precision ternary mark, the exact smallest maximum prime is:

| Arbitrary bad reports | Required distance | Least possible largest prime |
|---:|---:|---:|
| 1 | 3 | 629857 |
| 2 | 5 | 1180979 |
| 3 | 7 | 1377811 |
| 4 | 9 | 2283227 |
| 5 | 11 | 2755619 |

## Exact distance profile

Call a prime strong if its square period d is divisible by 19683. Equality at a prime has the direct branch d|(e−f) or the reflection branch e+f≡c mod d, when a reflection center c exists. Two different target addresses cannot use the direct branch at a strong prime. In the prescribed lane the sum is 2 mod 3. Of the first twelve strong primes only the **fourth** and **tenth** admit that sum on a reflection branch. Their centers mod 19683 are 6506 and 9008, so at most one can agree. Thus if r strong primes have appeared, the distance between different target marks over all rows is at least r for r≤3, and at least r−1 for 4≤r≤12.

Both bounds are attained even with all weaker primes up to the cutoff included. Choose Δ with valuation v₃(Δ)=8 divisible by every weaker-row period: the lcm of these periods and 3^8 suffices. For r≤3 any two starts in the lane separated by Δ give distance r. For r≥4 choose e so 2e+Δ=282068 mod 531441, the fourth row's reflection. This odd modulus permits division by 2 and the equation forces e≡1 mod 3. Then e and f=e+Δ agree at every weaker row and at the fourth strong row, and have distinct target addresses. Both may be made positive. This proves the exact lower bounds even against a bank using every preceding prime, and the strong rows alone meet the upper bounds. For b flagged erasures and t bad reports use the same distance thresholds 2t+b+1 whenever they lie in this finite profile.

In contrast to the eighth-digit case, the one-error result does not require any mutually incompatible pair of visible reflections: the first three rows already differ on every competing ninth-digit mark. The clash matters at the fourth and fifth error budgets. This recovers a marked verifier coordinate, not a new join exclusion. The [residue-precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) lens is to fix the clock level and the initial lane before counting available independent observations.

## Exact replay

A strong prime satisfies p=±1 mod (2·19683) by the split or nonsplit norm-one period bound. Thus only that short progression bank needs to be swept.

```js

function isPrime(n){if(n<2)return false;if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
function inventory(k,X){const m=3**k,ret=[];
for(let j=1;2*m*j-1<=X;j++)for(const sign of [-1,1]){
 const p=2*m*j+sign;if(p>X||!isPrime(p))continue;
 let x=7,y=2,L=0,c=null;
 do{if(x===7&&y===p-2)c=L;[x,y]=[(49*x+120*y)%p,(20*x+49*y)%p];L++}while(x!==7||y!==2);
 if(L%m===0)ret.push([p,L,c]);
}return ret;}
const R=inventory(9,2755619);
const want=[[472393,39366,null],[590489,295245,104094],[629857,78732,null],
[1062881,531441,282068],[1102249,275562,250696],[1180979,295245,null],
[1338443,334611,270370],[1377811,688905,64636],[1692737,846369,265530],
[2283227,570807,146789],[2480057,1240029,864784],[2755619,688905,null]];
if(JSON.stringify(R)!==JSON.stringify(want))throw Error(JSON.stringify(R));
const live=R.filter(([, ,c])=>c!==null&&c%3===2);
if(live.length!==2||live[0][2]%19683===live[1][2]%19683)throw Error("reflection bound");
console.log(R.length);

```
