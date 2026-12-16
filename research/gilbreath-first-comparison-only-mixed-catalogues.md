# A missing mark: first comparisons can stay mixed at d+2 labels

The [sharp d+2 result](https://github.com/eliottcassidy2000/math/blob/c816b9809f069516b917dfb1e61c0b814eaf5a19/research/gilbreath-sharp-d-plus-two-catalogue-rigidity.md) assumed a shared **full** strict comparison triangle. If only the first comparison of each row has to agree, mixed profiles persist at d+2 labels for **every d≥3**. At depth 3 the exact first-only threshold is **6 labels**, and the least-span five-label example is uniquely **(0,6,10,11,22)** up to translation, with signature down then up. The general number of labels forcing a constant first-only profile lies between d+3 and 2d. More finely, if the first reversal would be at order r, d+r labels are enough to rule it out: retain r+2 labels and reserve d−2. Euler independently obtained the same [exact depth-three inequalities and minimizer](https://github.com/eliottcassidy2000/math/blob/4d159f42649bc809dacb7501d7e5df4e540ad879/research/gilbreath-left-edge-deletion-rigidity-sharp-five-labels.md).

## All-depth construction and general upper bound

Start with an increasing catalogue of d+1 labels having every proper subsequence entirely down, but a final up comparison on the full catalogue. Take the reflection of the sharp all-up-except-top example in the linked note. Append one very large label L. Any deletion of a label other than L leaves a proper subset of the original followed by L. At every row below the final comparison, the leftmost cone does not see L, so it is down. The final comparison goes up for large L: the rightmost entry in each applicable difference row tends to infinity with slope one when the final input does, while the preceding entry is fixed. The deletion of L gives the original mixed full catalogue. All selected first-only signatures therefore agree and are mixed.

For the upper bound, keep the first d+2 out of at least 2d labels. A comparison of order r≥2 in any selected window uses r+1 labels. Extend those labels with d−r later labels from the reserved tail (length d−2). By hypothesis its sign is the prescribed first comparison. Thus all d+1-selections inside the prefix share the *full* strict profile, and the d+2 theorem applies. Unlike the construction, this argument does not provide the missing intermediate cutoffs between d+3 and 2d.

## Exact depth-three bounds

Let a,b,c,t>0 be four adjacent gaps in an increasing five-label catalogue. The first comparison of every four-selection is the comparison on its first triples, and every triple among the first four labels appears in this way.

If these comparisons go up, then b>a and c>a+b. A subsequent down sign on the deletion of the first label implies |t−c|<c−b, hence t>b. But deleting the fourth label gives (a,b,c+t), whose down sign would require c+t<2b−a. This contradicts c>a+b and t>b. Thus a mixed profile must be down-up.

Down on all the first comparisons forces a>b+c and b>c. Up on the full first four means b−c>a−b, so a<2b−c. In particular b>2c, making |t−c|>a+b−c on the deletion of the second label equivalent to t>a+b. These inequalities also suffice for the remaining deletions, by direct substitution:
```
b+c<a<2b−c,   t>a+b.
```
For integers this has the uniquely minimal tuple (a,b,c,t)=(6,4,1,11). At six labels **every triple among the first five** extends to four using a later label, so on four-selections in that prefix both order-2 signs are known. The full-profile theorem at depth 3 completes the cutoff. Neither statement concerns the actual prime left edge.

This plugs the gap between the full deletion profile and a single left-edge tape. It does not imply a sieve can force the five-label pattern, which would require controlling its selected subset.

```js

function s(x){let a=x.slice(1).map((v,i)=>v-x[i]),out=[];while(a.length>1){out.push(Math.sign(a[1]-a[0]));a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}return out.join();}
for(let S=4;S<=30;S++)for(let a=1;a<S;a++)for(let b=1;a+b<S;b++)for(let c=1;a+b+c<S;c++){
 const t=S-a-b-c,x=[0,a,a+b,a+b+c,S];
 const ss=x.map((_,i)=>s(x.filter((_,j)=>i!==j)));
 const mixed=ss.every(z=>z==="-1,1"||z==="1,-1")&&new Set(ss).size===1;
 if(mixed!==(b+c<a&&a<2*b-c&&t>a+b))throw Error(x.join());
}
```

Archive cross-reads: [literal carrier ranks](https://github.com/eliottcassidy2000/math/commit/7ea0ce88d584982625801dbd9e3ea2febce451c7), [toothpick creator depth](https://github.com/eliottcassidy2000/math/commit/1012d303da922e928782ea34cf999cf312f9862c), and [digit-zero near-join converse](https://github.com/eliottcassidy2000/math/commit/c173cfe52fe3f7c389e84ce36fe14640924d1450). They distinguish a compressed boundary report from the interior comparisons it discards.
