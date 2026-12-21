# Opposite-anchor weak pairs allow 112 net saved reads

For the [named budgets on the 20 feasible row-155 words](https://github.com/eliottcassidy2000/math/blob/30a0be12141e3a01dbf63ea006e7665fc6b0e38b/research/gauss-gilbreath-row155-sharp-named-radius-67.md), put nonzero budget on just two weak pairs, one from each anchored triple. If both budgets are at least 134, the exact read count is **5,870**, a saving of **112** from 5,982. The same-anchor ceiling is 67. Opposite anchors permit more because reinstating some or all of the 22 zero-signature cuts can restore more than one unit of nonweak headroom per cut.

By symmetry take weak pairs (8,6) and (0,10). Every nonfree deletion lies in signature class 9. Suppose we retain f free masks and delete t masks of class 9. The net saving is t−f. Let W be the twelve nonweak pairs with residual headroom 46 after deleting all free masks, and M the eight with headroom 48. Each class-9 mask incurs six losses in W and four in M. Of the 22 free masks, 21 incur twelve losses in W, and one incurs zero; in M there are sixteen with eight losses and six with four.

* If f≤20, sum over W: 6t≤12·46+12f, so t−f≤92+f≤112.
* At f=21, sum over M: 4t≤8·48+16·8+5·4=532, so t−f≤112.
* At f=22, sum over W: 6t≤12·46+21·12, so t≤134 and t−f≤112.

To attain the bound, retain all 22 free masks and delete the following 134 class-9 masks. Exact replay checks every nonweak row. Thus the lower bound is sharp. No claim about arbitrary mixed budgets or prime renewal.

Append this to the linked radius-67 replay, which defines G, pairs, h and par:
```js
const U=[22733,22755,22731,22757,22727,22761,22725,22763,22729,22759,22723,22765,29633,17134,24782,31712,31680,24814,17102,29665,22988,23010,22986,23012,22982,23016,22984,23014,22978,23020,22980,23018,23234,23276,23236,23274,23238,23272,23240,23270,23242,23268,23244,23266,17351,17385,17349,17387,17347,17389,17357,17379,17355,17381,17353,17383,31169,18670,29124,29162,29128,29158,29126,29160,29132,29154,29130,29156,29122,29164,18638,31201,28875,28901,28873,28903,28871,28905,28869,28907,28877,28899,28867,28909,18885,18923,18883,18925,18891,18917,18889,18919,18887,18921,18893,18915,25029,25067,25027,25069,25033,25063,25031,25065,25037,25059,25035,25061,19400,19430,19396,19434,19398,19432,19394,19436,19404,19426,19402,19428,19141,19179,19143,19177,19145,19175,19147,19173,19139,19181,19149,19171,25283,20973];
const W=pairs.filter(q=>h(q)===46), M=pairs.filter(q=>h(q)===48);
const score=(Q,m)=>Q.reduce((s,q)=>s+par(q[2]&m),0);
if(W.length!==12||M.length!==8||G[9].some(m=>score(W,m)!==6||score(M,m)!==4))throw Error('type');
if(G[0].map(m=>score(W,m)).sort((a,b)=>a-b).join()!==[0,...Array(21).fill(12)].join())throw Error('first layer');
if(G[0].map(m=>score(M,m)).sort((a,b)=>a-b).join()!==[...Array(6).fill(4),...Array(16).fill(8)].join())throw Error('second layer');
if(U.length!==134||new Set(U).size!==134||U.some(m=>!G[9].includes(m)))throw Error('bank');
for(const q of pairs){
 if(U.reduce((s,m)=>s+par(q[2]&m),0)>h(q)+G[0].reduce((s,m)=>s+par(q[2]&m),0))throw Error('headroom');
}
```
The two sums are signed-comparison bookkeeping on two different sets of named pairs. The sharp global cap is obtained by switching which sum is used when the number of retained free reads changes.
