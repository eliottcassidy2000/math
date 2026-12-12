# The second nonzero quartic tournament shell

For two labeled tournament signings let k count the four-cycle sign products on which they disagree. Switches and global reversal are invisible. Let t be the minimum number of arc flips after these operations. Put Q=(n−2)(n−3).

The first shell k=Q is the [one-arc shell](https://github.com/eliottcassidy2000/math/commit/7dd7cc0b0df7518f257e7861b15aa5e64bedc4c6). For n≥5 the second distinct positive weight is
```
k = 2(n−3)².
```
For n≥7 it consists exactly of two adjacent flipped arcs modulo switching and reversal. This is also true at n=5. At n=6 one extra type (a flipped triangle) appears. There are 15 second-shell relative classes at n=5, and 70 at n=6 (60 adjacent-pair classes and 10 triangle classes). At n≥7 there are n·binom(n−1,2) classes. The four-vertex code has only one positive weight.

## Coarse stability from a rooted spectral cut

For a root, first switch the relative labeling so every root edge agrees. The changed edges of the leaves are a subset of the vertices of L(K_{n−1}), the line graph of the complete graph. The rooted four-cycle disagreements are exactly the edges of the cut of that subset, by the rooted code interpretation. Set N=binom(n−1,2) and let a≤N/2 be the smaller side of the cut (one may reverse and then switch the root back). Thus t≤a.

The spectral gap of L(K_s) is s for s≥4: the incidence matrix B of K_s satisfies BBᵗ=(s−2)I+J and its line adjacency is BᵗB−2I. The centered cut indicator now gives cut size at least (n−1)a(1−a/N). Choose the root with the smallest rooted discrepancy. As each disagreeing cycle is read at four roots,
```
(n−1)t(1−t/N) ≤ 4k/n,
so t ≤ 8k/[n(n−1)].
```
This reconstructs a bounded number of edge edits from any O(n²) quartic defect; a rank or all-root count alone does not give that inverse direction.

## Second shell

Any changed arc is on Q cycles; two changed arcs sharing a vertex lie together on n−3 cycles, and a disjoint pair lies together on two cycles. The degree-four parity inequality a−(a mod 2)≤2 binom(a,2) therefore gives, in a t-edge representative,
```
t(n−3)(n−1−t) ≤ k ≤ tQ  (n≥5).
```
For a pair of adjacent changed arcs the count is exactly 2Q−2(n−3). For disjoint arcs it is 2Q−4. At n≥7 neither pair can reduce to zero or one flip by switching/reversal: every nontrivial cut or complemented cut has at least n−1 edges. The same fact ensures all two-edge representatives define distinct classes for n≥7, because their symmetric differences have size at most four.

Suppose k≤2(n−3)². For n≥11 the rooted spectral inequality rules out t≥8, since 8≤N/2 and
```
8(1−8/N) > 8(n−3)²/[n(n−1)].
```
On 3≤t≤7 the concave lower bound t(n−1−t) is minimized at an endpoint, and both endpoints exceed 2(n−3). For n=8,9,10 the same spectral inequality bounds t by 4,4,5 respectively; their endpoint bounds again exceed 2(n−3). For n=7 it bounds t by 4. Only t=4 could tie the proposed second weight; equality forces all six pairs of flipped edges to meet, since an adjacent pair shares four cycles while a disjoint pair shares only two. Four pairwise meeting distinct edges form a star. Switching its center replaces its four edges by the other two, contradicting minimal t=4. This leaves exactly the announced pairs.

At n=5,6 one can enumerate the 2^(binom(n−1,2)−1) choices after normalizing the root star and identifying reversal. The following finite replay gives the small cases; the degree pattern of each shortest three-flip representative at n=6 is (0,0,0,2,2,2).
```js
for (const n of [4,5,6]) {
  const E=[], id={};
  for(let j=1;j<n;j++)for(let i=0;i<j;i++){id[[i,j]]=E.length;E.push([i,j]);}
  const f=(i,j)=>1<<id[[Math.min(i,j),Math.max(i,j)]];
  const pc=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
  const C=[],S=[], hist={};
  for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)
    for(let d=c+1;d<n;d++)for(const u of [[a,b,c,d],[a,b,d,c],[a,c,b,d]])
      C.push(u.reduce((x,i,j)=>x^f(i,u[(j+1)%4]),0));
  for(let z=0;z<1<<(n-1);z++){
    let x=0;E.forEach(([i,j],k)=>{if(((z>>i)^(z>>j))&1)x|=1<<k;});
    S.push(x,x^((1<<E.length)-1));
  }
  const free=E.flatMap(([i],k)=>i===0?[]:[k]);
  for(let z=0;z<1<<(free.length-1);z++){
    let x=0;free.forEach((k,j)=>{if((z>>j)&1)x|=1<<k;});
    const w=C.filter(y=>pc(x&y)%2).length, t=Math.min(...S.map(y=>pc(x^y)));
    (hist[w]??={})[t]=1+(hist[w][t]??0);
    if(n===6&&w===18&&t===3)for(const y of S)if(pc(x^y)===3){
      const d=Array(n).fill(0); E.forEach(([i,j],k)=>{if(((x^y)>>k)&1){d[i]++;d[j]++;}});
      if(d.sort().join("")!=="000222")throw Error("nontriangle");
    }
  }
  console.log(n,Object.entries(hist).slice(0,3));
}
```
