# Frozen 30-cycle identification: nine fixed reads versus six adaptive

Among the 62 single cycles on the fixed [span-683 sites and label palette](https://github.com/eliottcassidy2000/math/blob/5546c51f7727fd78ba6b57a88f88cf0b1a48a31b/research/gilbreath-frozen-guard-full-fibers-and-30-edge-mark-budget.md), the least number of **fixed truthful binary edge-membership queries** that identifies an arbitrary cycle is exactly **9**. [Adaptive queries take 6](https://github.com/eliottcassidy2000/math/blob/06302245f096ed831d4c8751ede169ea200c27ea/research/gilbreath-frozen-30-guard-full-identification-ten-adaptive-reads.md). This is full identification, not recognizing the original, which takes two fixed reads.

A nine-edge bank, low endpoint first, is:

    (102,665), (132,641), (132,575), (42,683), (42,641),
    (72,575), (96,617), (48,467), (78,545).

It gives 62 distinct answer words when evaluated on the exact fiber.

## Exhaustion in 149 nodes at budget eight

An edge with constant membership never helps. Identical or complementary columns are interchangeable for fixed truthful questions; two from the same class never help. Quotienting the 101 physical edges in this way leaves 87 nonconstant query patterns.

For a proposed budget q, maintain the answer classes under the already chosen queries. With l slots left, anything ultimately selected must split each current class into pieces of size at most 2^(l−1), regardless of its position in the fixed bank. Further, its separation count on unresolved pairs cannot increase later: if even l times the greatest current count is below the number of still tied pairs, the budget fails. After these tests choose one still-tied pair with fewest available separators. Every completion contains a separator of that pair; branch on the first included separator in decreasing separation-count order. Excluding earlier alternatives makes these branches disjoint and exhaustive, with no adaptive alteration to the output bank. This explores 1, 7 and 149 nodes for q=6,7,8 respectively; q<6 cannot encode 62 states. A second independent search branching directly on all pairwise difference supports found the same lower bound and the same nine-edge set.

Append this to the [frozen-board replay](https://github.com/eliottcassidy2000/math/blob/5546c51f7727fd78ba6b57a88f88cf0b1a48a31b/research/gilbreath-frozen-guard-full-fibers-and-30-edge-mark-budget.md), where a contains the 30-board and marks lists the differences from its original cycle. Checking a difference from the original membership bit is a fixed relabeling of the truthful answer, so the same bank works with raw membership.

```js
const words=[[],...a.marks],Full=(1n<<62n)-1n,M=new Map();
for(let e=0;e<a.E.length;e++){
 let x=words.reduce((s,w,i)=>w.includes(e)?s|1n<<BigInt(i):s,0n), y=Full^x;
 x=x<y?x:y;if(!x)continue;let k=x.toString();
 if(!M.has(k))M.set(k,[]);M.get(k).push(e);
}
const solve=(C,max=12)=>{
const pop=x=>{let n=0;while(x){n++;x&=x-1n}return n};
const masks=C.map(([x])=>BigInt(x)), full=(1n<<62n)-1n;
const pc=new Uint8Array(65536);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const cnt=a=>pc[Number(a&65535n)]+pc[Number(a>>16n&65535n)]+pc[Number(a>>32n&65535n)]+pc[Number(a>>48n&65535n)];
const pair=[];for(let i=0;i<62;i++){pair[i]=[];for(let j=0;j<i;j++){let D=0n;for(let k=0;k<masks.length;k++){let x=masks[k];if(((x>>BigInt(i))^(x>>BigInt(j)))&1n)D|=1n<<BigInt(k)}pair[i][j]=D;}}
const bits=Array.from({length:62},(_,i)=>[1n<<BigInt(i),i]), edges=masks.map((_,i)=>1n<<BigInt(i)), ALL=edges.reduce((a,b)=>a|b,0n), N=edges.length;
let reports=[];
for(let q=6;q<=max;q++){
let nodes=0;
function rec(G,A,left,H){
 nodes++;if(!G.length)return H;if(left===0)return null;
 let cap=2**(left-1),AJ=0n,F=[],maxD=0,S=0;
 for(let g of G)S+=g[1]*(g[1]-1)/2;
 for(let i=0;i<N;i++)if(A&edges[i]){
 let m=masks[i],u=0,valid=true;
 for(let [g,l] of G){let p=cnt(g&m);if(p>cap||l-p>cap){valid=false;break;}u+=p*(l-p)}
 if(valid&&u){maxD=Math.max(maxD,u);AJ|=edges[i];F.push([u,i]);}
 }
 if(maxD*left<S)return null;
 let M=null,k=1e9;
 for(let [g,l] of G){
 let v=bits.filter(([x])=>g&x).map(x=>x[1]);
 for(let i=1;i<l;i++)for(let j=0;j<i;j++){let d=pair[v[i]][v[j]]&AJ,t=pop(d);if(t<k){M=d;k=t;}if(!k)return null;}
 }
 F.sort((a,b)=>b[0]-a[0]);
 for(let [,i] of F){if(!(edges[i]&M))continue;AJ^=edges[i];let v=[],m=masks[i];
 for(let [g,l] of G){let x=g&m,y=g^x,p=cnt(x);if(p>=2)v.push([x,p]);if(l-p>=2)v.push([y,l-p]);}
 let a=rec(v,AJ,left-1,[...H,i]);if(a)return a;}
 return null;
}
let r=rec([[full,62]],ALL,q,[]);reports.push([q,nodes,r?.map(i=>C[i][1][0])??null]);if(r)break;
}
return reports;};
const Z=solve([...M],9);
if(M.size!==87||JSON.stringify(Z)!=='[[6,1,null],[7,7,null],[8,149,null],[9,342,[61,20,19,7,12,73,81,90,46]]]')
 throw Error('fixed-budget census');
const ids=Z.at(-1)[2];
if(new Set(words.map(w=>ids.map(i=>+w.includes(i)).join(''))).size!==62)
 throw Error('two cycles collide');
```

The [noisy-trace atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) separates targeted recognition from whole-state recovery. Here even without noise, requiring the **same physical edges for every unknown cycle** costs three additional questions. This is a finite modular guard fiber, not a consecutive-prime occurrence.
