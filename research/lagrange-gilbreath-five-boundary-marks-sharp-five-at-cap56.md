# Five boundary marks force five adaptive driver digits at cap 56

**PROVED** sharp budget at this even cap for five named strict boundary marks followed by extreme entries. This gives a higher-mark example beyond [the four-mark first cutoff at 22](https://github.com/eliottcassidy2000/math/blob/acb1c7064a4b77bc59fc067a1e330050cbc019d2/research/riemann-gilbreath-four-marks-first-four-bit-cap22.md). The search uses [Euler's finite observer](https://github.com/eliottcassidy2000/math/blob/20ee0bb19d12baada0329752c78abea09681625c/research/euler-gilbreath-many-marks-next-driver-candidate-cap.md); the lower certificate below uses only direct absolute differences. The [older finite transfer-coding archive](https://github.com/eliottcassidy2000/math/blob/03e5684d45c69867ab28738b3c9d6b5d6ebcbba1/research/gilbreath-wall-full-transfer-coding-threshold-six.md) is related through distinguishability, not through the number or limit of digits.

Set C=56 and take the five initial marks (3, 43, 36, 44, 46). For each word below, append 0 for a 0 and 56 for a 1, in order going inward. The five marked sites count as the first five entries in each resulting tape. The first 32 outer drivers, including the source value, are identical:
```
3, 40, 33, 32, 27, 6, 3, 2, 1, 36, 3, 10, 3, 2, 1, 0, 5, 24, 1, 12, 7, 4, 1, 2, 33, 30, 25, 2, 3, 10, 5, 2
```
The next driver is as listed:
| Next | Extreme word |
|---:|---|
| 1 | `0000010100001100111010010001` |
| 3 | `0000010100001100111010010110` |
| 5 | `0000010100001100111010011000` |
| 9 | `0000010100001100111010010111` |
| 17 | `0000010100001100111010011010` |
| 33 | `0000010100001100111010010000` |

These values consist of 1 plus one bit flip from weights 2,4,8,16,32, or 1 itself. As long as every answer agrees with 1, each queried digit excludes at most one of the other five. All five digit queries are therefore necessary along that branch. They suffice universally at cap 56: the known marked values and even extreme entries determine the low bit by Pascal parity, and only five higher positions can occur. The first caps that *could* admit such a five-bit example are 34 and above (at or below even 32 the maximum is excluded by the strict entry and the low bit is known). No minimum cap for five marks is claimed here.

The table needs no state compression to replay. For each raw tape, iteratively replace adjacent entries by absolute differences and keep the outer entry on each row. A suffix-state reachability check also gives exactly the listed six numerical possibilities after this history. The fit is an exact synthetic observer example, not an arithmetic occurrence or a prime-side cap.

```js
const C=56,marks=[3,43,36,44,46],hist=[3,40,33,32,27,6,3,2,1,36,3,10,3,2,1,0,5,24,1,12,7,4,1,2,33,30,25,2,3,10,5,2];
const table=[[1,"0000010100001100111010010001"],[3,"0000010100001100111010010110"],[5,"0000010100001100111010011000"],[9,"0000010100001100111010010111"],[17,"0000010100001100111010011010"],[33,"0000010100001100111010010000"]];
for (const [last,s] of table) {
 const a=[...marks,...[...s].map(q=>+q*C)], y=[a[0]];
 for(let n=a.length-1;n>0;n--){
  for(let i=0;i<n;i++)a[i]=Math.abs(a[i]-a[i+1]);
  y.push(a[0]);
 }
 if(y.pop()!==last || String(y)!==String(hist))throw Error("tape");
}
```
