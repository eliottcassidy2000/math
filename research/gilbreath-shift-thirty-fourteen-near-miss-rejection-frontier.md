# The four-read screen survives, but its old best order does not

Add the [certified fourteen-extra tuple](https://github.com/eliottcassidy2000/math/blob/adb771068a14a828df4c69d10314e6bf6ca83072/research/gilbreath-shift-thirty-held-out-wheel-and-certified-fourteen-extra-tuple.md) to the [thirteen recorded near-miss rows](https://github.com/eliottcassidy2000/math/blob/0c690af8a3dad975f1d2be52d48c6f78aa6eb433/research/gilbreath-shift-thirty-thirteen-near-miss-rejection-frontier.md). Its offset list is {28,108,156,168,210,214,234,478,486,498,556,634,640,660}, disjoint from the old order (184,180,40,64).

The full fourteen-row catalogue still takes exactly **four** fixed probes to reject in the worst case. An optimal order is **(184,288,648,634)**. The best uniform-catalogue total is 29, mean **29/14**, even if the maximum path length is unrestricted; there are 14 mean-optimal orders of length at most four. If one hit can disappear, the exact fixed budget rises from seven to **eight**. One attaining bank is {64,190,40,288,28,498,184,180}.

The positive-offset catalogue now contains twelve certified complete rows and two recorded probable-prime masks. For the latter, a confirmed extra at any tested offset rejects; the absence of a hit never certifies consecutiveness.

## Replay patch

Start with the linked thirteen-row replay. Add K and change the definition of A and F as follows:

```js
const K=[28,108,156,168,210,214,234,478,486,498,556,634,640,660];
const A=I.map((o,i)=>[o,M[i]|(H.includes(o)?1<<11:0)|(J.includes(o)?1<<12:0)|
 (K.includes(o)?1<<13:0)]).filter(x=>x[1]),F=16383;
```

Replace 8192 by 16384 in the memo key, both row bounds 13 inside the double-cover search by 14, and change unbounded cost to cost(F,14). Replace the final check with:

```js
const r=analyze();
if(r.three.length||r.depth[2][1][0]!==29||r.depth[2][1][2]!==14||
   r.unbounded[0]!==29||r.robust[0]!==8)throw Error(JSON.stringify(r));
```

The stopping-time optimization is the sum over remaining rows, with censoring only after the first hit. The robustness replay retains two copies per mask and tests distinct physical offsets. Earlier budgets do not imply these: a new row can avoid the whole old best bank even when another bank of the same size still works.
