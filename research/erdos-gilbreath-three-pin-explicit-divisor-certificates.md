# Six explicit divisors finish the three-pin crown exclusion

**FINITE-EXACT.** The [three-pin nonstar exclusion](https://github.com/eliottcassidy2000/math/blob/1d33adc9d4e24788f5f5dacdfd0651ebf25409f8/research/riemann-gilbreath-three-pin-nonstar-exclusion.md) needs no modular exponentiation at its final gate. The projected intervals, following the same CRT and local tests, give 29,880,720 differences after the CRT, 9,195 after all local projections, and six after testing frozen forms through 997. In order of their surviving charts, the six residual differences are eliminated by these explicit divisors:

| Pin mask | Difference \(t\) | Required retained value | Divisor | Cofactor |
|---:|---:|---:|---:|---:|
| 140 | 16,002,751,272 | 40,082,604,373,631 | 1,409 | 28,447,554,559 |
| 161 | -9,322,447,641 | 105,870,703,732,207 | 1,069 | 99,037,141,003 |
| 161 | -9,651,605,678 | 22,637,460,874,001 | 1,229 | 18,419,414,869 |
| 161 | -54,209,365,561 | 125,565,886,203,721 | 1,103 | 113,840,332,007 |
| 161 | -26,840,185,437 | 62,343,080,117,287 | 1,009 | 61,786,997,143 |
| 266 | -877,435,427 | 46,743,860,119,409 | 1,097 | 42,610,629,097 |

These values use exactly the frozen two-component forms from the projected difference; choosing the third translation differently cannot change them. Thus trial divisors through 1,409 suffice on the original bounded strips after the prescribed prefilters. This does not change the distinction between unconditional nonstar exclusion and the conditional three full-shore completions.

## Replay supplement

In the first stage of the cited replay, retain the lower-corner array and the component labels for the second stage: replace `surviving.push({mask,local,constants:` by `surviving.push({mask,local,A:A.map(String),B,constants:`. This is solely a data handoff; it changes no sieve. The second stage can now replace its final Fermat test by exact direct division. For a short replay put the following bank just before the loop over CRT candidates, and substitute its check for the Fermat test. Run the original outer census assertions as written.
```js
const terminal=new Map([
 ["140:16002751272",[40082604373631n,1409n,28447554559n]],
 ["161:-9322447641",[105870703732207n,1069n,99037141003n]],
 ["161:-9651605678",[22637460874001n,1229n,18419414869n]],
 ["161:-54209365561",[125565886203721n,1103n,113840332007n]],
 ["161:-26840185437",[62343080117287n,1009n,61786997143n]],
 ["266:-877435427",[46743860119409n,1097n,42610629097n]]
]);
// At each surviving candidate, immediately after "after++":
const cert=terminal.get(s.mask+":"+t);
if(!cert)throw Error("unexpected surviving candidate");
const [value,p,q]=cert;
if(!n.includes(value)||p*q!==value||p<=1n||q<=1n)
 throw Error("invalid terminal divisor");
```
