# The two 60-word elliptic sectors are signed-cube isometric

The equal variances in [Euler's moment calculation](https://github.com/eliottcassidy2000/math/blob/08a00de9fc371927db32f91cce419efc14bc95cc/research/euler-elliptic-optimal-distance-exact-moments.md) are not a coincidence. The underlying distance polynomials are **identical**, and more is true: the cyclic-interval sector and the disjoint midpoint corner in the [pair-distance atlas](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md) are related by a signed permutation of their 20 coordinates. Thus every unmarked multiword distance law and the internal optimal reconfiguration graph agree, even though the physical coordinate marks and doubling/tripling charts differ.

In the indexing of the [corner replay](https://github.com/eliottcassidy2000/math/blob/fba8ead681dcb0e62203250ec4be984eaf179474/research/elliptic-level11-weighted-optimal-orientation-degeneracy.md), send input coordinate i to the following output coordinate, and flip its bit at the listed positions:
```
permutation: 0 3 4 7 8 1 2 5 6 9 10 13 14 17 18 11 12 15 16 19
flip at i:   0 1 1 0 0 1 1 0 0 1 1 0 0 1 1 0 0 1 1 0
```
The exact replay below tests all 60 intervals against the independently generated corner set. Both lists are distinct and the mapping is injective, so membership for all 60 proves equality. This verifies not just the variance or the pairwise histogram. For example [Cauchy's interval detours](https://github.com/eliottcassidy2000/math/blob/7b539e8672e5e311c9bfa4f3479c811f7db8d51e/research/cauchy-elliptic-optimal-interval-reconfiguration.md) occur with the same script counts in the corner's internal graph. Likewise both sectors have mean 10 and variance 1474/45 in unweighted word units.

## The interval symmetry group is larger than circle symmetry

The full signed-coordinate stabilizer has **40,960 elements**. Partition the bits into the ten antipodal pairs. The absolute coordinate correlations identify the pairs (the uniquely strongest off-diagonal magnitude is 13/15) and detect nearest neighbors in the quotient ten-cycle (the next magnitude is 4/5). Thus the coordinate permutation must induce one of its 20 dihedral symmetries, with at most 2^10 ways to swap antipodes. For a fixed permutation at most two sign assignments are possible: any two differ by a constant choice on each connected component of the nonzero-correlation graph, which is connected since consecutive coordinates correlate.

All these upper bounds attain. Circle dihedral symmetries project onto the quotient dihedral group. A swap of either antipodal pair combined with flipping both its bits preserves the code. If its bits differ, the operation leaves the word fixed. Otherwise, in a length-nine interval this is the unique pair of missing opposite ends and it extends the interval to length eleven; in a length-eleven interval it contracts it to length nine. Length-ten intervals are unchanged. These ten corrected swaps are independent. Finally global complement is a second sign choice for each allowed permutation. The count is 20·2^10·2.

A genuine difference only emerges after specifying how the original coordinates are transported. For instance the labeled pair (0,1) has normalized sign correlation 4/5 in the interval indexing but zero in the corner indexing. If the marks are allowed to move by the signed permutation above, no statistic based solely on the metric of the unmarked code can separate these two factors. This is a finite tournament model, not a statement about BSD rank.

## Exact replay

```js
const P=[];for(let l=9;l<=11;l++)for(let j=0;j<20;j++){let w=0;for(let k=0;k<l;k++)w|=1<<((j+k)%20);P.push(w);}
const edges=[1,3].map((d,k)=>Array.from({length:20},(_,i)=>{
 const a=i%2,b=i>>1;return [2*((b+(k?1:4))%10)+(a+d)%2,((a+d)>>1)&1];
}));
const cycles=[], seen=new Set();
for(let i=0;i<20;i++)if(!seen.has(i)){
 let v=[],j=i;while(!seen.has(j)){seen.add(j);v.push(j);j=edges[0][j][0];}cycles.push(v);
}
const assignments=cyc=>cyc.flatMap((_,defect)=>[0,1].map(first=>{
 let word=0,x=first;
 cyc.forEach((i,j)=>{word|=x<<i;x^=edges[0][i][1]^(j===defect?1:0);});return word;
}));
const Q=[];
for(const a of assignments(cycles[0]))for(const b of assignments(cycles[1])){
 const w=a|b;
 if(edges[1].reduce((t,[j,s],i)=>t+(((w>>i)^(w>>j)^s)&1),0)===2)Q.push(w);
}
const sign=(w,i)=>1-2*((w>>i)&1);
const d=(a,b)=>{let x=a^b,n=0;while(x){n++;x&=x-1;}return n;};

const pi=[0,3,4,7,8,1,2,5,6,9,10,13,14,17,18,11,12,15,16,19],flip=[0,1,1,0,0,1,1,0,0,1,1,0,0,1,1,0,0,1,1,0];
const image=P.map(w=>pi.reduce((v,j,i)=>v|(((w>>i&1)^flip[i])<<j),0));
if(new Set(Q).size!==60||new Set(image).size!==60||image.some(w=>!Q.includes(w)))throw Error("not isometric");
```
