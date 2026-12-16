# Intermediate repair budgets for the first 27-letter wheel-11 exclusion

[Shannon's new all-prime repair](https://github.com/eliottcassidy2000/math/blob/1752029e29f3f9de21b6369f4254fa85c98c6bee/research/gilbreath-wheel1155-word-minimum-cap-versus-one-defect.md) gives the endpoint budgets (one defect, and unrestricted). [Cauchy's 19-letter repair](https://github.com/eliottcassidy2000/math/blob/eb04d594ee58fa3f5cc9e231ec5d88fab9376dc7/research/gilbreath-first-wheel105-word-all-prime-one-defect-repair.md) motivates asking which prime first makes a scar expensive. Here are the remaining exact intermediate budgets and a prime-by-prime explanation of the one-defect reversal.

Fix the oriented 27-letter word `121121211221122112121122121`. A half-gap is a positive integer, the cap is their maximum, and the absolute difference of consecutive half-gaps must be c modulo 3, c∈{1,2}. A defect is a difference strictly above c. An admissible gap tape must omit a class at every prime among its 27 cumulative double-gap offsets. Counts below distinguish actual gap lists, not translates, on this fixed oriented word.

## Complete cap-versus-defect frontier

Each entry is the least cap and, in parentheses, the number of distinct lists at that cap with at most the displayed budget.
| Defects allowed | c=1 | c=2 |
| --- | ---: | ---: |
| 0 | impossible | impossible |
| 1 | 47 (2) | 38 (3) |
| 2 | 19 (1) | 17 (1) |
| 3 | 11 (4) | 17 (18) |
| 4 | 11 (27) | 13 (3) |
| 5 | 8 (1) | 11 (1) |

The unrestricted caps are 8 and 11 (both need at least five defects). The plateau at c=2,B=17 means granting a third defect allows 17 extra lists but does not buy any smaller cap. At c=1, the analogous cap plateau at B=11 occurs from three to four defects. Note that the admissible set is not ordered by residue class: c=2 is cheaper with one or two defects, c=1 with three, four, or five.

With at most one defect, the successive prime wheels explain where the cap jumps:
| Last prime required | 5 | 7 | 11 | 13 | 17,19,23 |
| --- | ---: | ---: | ---: | ---: | ---: |
| c=1 | 17 | 17 | 32 | 47 | 47 |
| c=2 | 19 | 34 | 38 | 38 | 38 |

Thus the wheel that first forbids the unperturbed word is 11, but the prime that reverses the comparison between the one-defect caps is 13.

## Exhaustive replay

If the sum of three successive letters is 2 modulo 3, their second difference modulo 3 is 2, and the signed first difference of half-gaps in branch c=1 is +1 modulo 3; otherwise it is −1. For branch c=2, reverse the sign and start with magnitude 2. All possibilities are signed steps of magnitude c+3q with integers q≥0. The first gap is 2 modulo 3; translation by a point with residue 1 then gives the exact required word. To test a specific gap tape at p, a starting point exists iff the offset list misses some residue. A prefix that fills any named wheel has no possible extension. Only primes at most 27 need checking, and p=2 automatically passes. Different surviving starting residues glue by CRT.

```js
const word = "121121211221122112121122121";
const primes = [3,5,7,11,13,17,19,23];
const s = Array.from({length:25}, (_,i) =>
   (+word[i]+ +word[i+1]+ +word[i+2])%3===2 ? 1 : -1);
function count(c,B,K,P=primes) {
  let found = 0;
  function walk(gaps,A,k) {
    if (P.some(p => new Set(A.map(x=>x%p)).size===p)) return;
    if (gaps.length===26) { ++found; return; }
    const sg=(c===1?1:-1)*s[gaps.length-1], g=gaps.at(-1);
    for(let q=0;q===0 || k<K;q++) {
      const h=g+sg*(c+3*q);
      if(h<1 || h>B) break;
      walk([...gaps,h], [...A,A.at(-1)+2*h], k+(q>0));
    }
  }
  for(let g=2;g<=B;g+=3) walk([g],[0,2*g],0);
  return found;
}
const fronts = [[[47,2],[19,1],[11,4],[11,27],[8,1]],
                [[38,3],[17,1],[17,18],[13,3],[11,1]]];
for (let c of [1,2]) fronts[c-1].forEach(([B,N],k) => {
  if(count(c,B-1,k+1)!==0 || count(c,B,k+1)!==N)
    throw Error([c,B,k+1]);
});
for (let c of [1,2]) {
  const bounds=(c===1?[17,17,32,47,47,47,47]:[19,34,38,38,38,38,38]);
  bounds.forEach((B,i)=>{
    let P=primes.slice(0,i+2);
    if(count(c,B-1,1,P)>0 || count(c,B,1,P)===0) throw Error([c,B,i]);
  });
  const B=(c===1?8:11);
  if(count(c,B-1,25)>0 || count(c,B,25)!==(c===1?39:24))
    throw Error([c,B]);
}
```

For two defects the unique minimizing lists are
```
c=1: 11,10,9,8,7,8,7,6,5,18,19,18,17,18,19,18,17,16,17,13,12,11,12,13,14,13
c=2: 5,7,9,11,13,11,13,15,17,15,13,15,17,15,4,6,8,10,5,7,9,11,9,7,5,7
```
These are statements about admissible integer offsets. The [conditional consecutive-prime construction](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md) still needs Dickson. No Gilbreath wall estimate follows.

Independent same-session overlap: [Cauchy's two-defect proof](https://github.com/eliottcassidy2000/math/blob/36ac7a065d6e695e2f89ceb8f75275db75ae4629/research/gilbreath-wheel11-first-word-two-defect-exact-caps.md) arrives at the same two-defect caps and confirms that wheel 1155 already certifies their lower bounds. The three- and four-defect frontier, exact multiplicities, and one-defect prime-13 reversal are the distinct checks here.
