# The observed five-gap obstruction needs modulus four on its full chamber

The [first five-gap observed obstruction](https://github.com/eliottcassidy2000/math/blob/06526a44df4cca7d9673a8497859fd8ab2330d0c/research/gilbreath-five-gap-first-no-single-comparison-chambers.md) gives a mod-three paired checksum for its three genuinely seen prime charts. That is exact on those three; the **full** bag-and-sign chamber has two additional permutations. Here are all five, in raw gap units:
```
gaps              apex   (g1+g2)/2 mod 3   (g1+g5)/2 mod 4
 6,2,30,12,10       8            1                 0
12,6,30,10,2        6            0                 3
12,2,30,10,6        2            1                 1
10,6,30,12,2       12            2                 2
10,2,30,12,6        8            0                 0
```
The sign word is -+--+---+-, keeping the order of comparisons from the original replay. The mod-three checksum loses the newly admitted apex 2, and also mixes apexes 6 and 8. Four is the **least** possible report alphabet size for any single exact checksum of the full chamber, because four distinct apexes occur. The unweighted endpoint sum modulo four attains it, and so does (g2+g4)/2 mod 4 up to relabeling. This asks for the apex, not the full gap arrangement: the two apex-eight arrangements intentionally stay merged.

A minimal replay computes the chamber independently from the bag; no primality assumption is needed for the two new alternatives:
```js
const bag=[2,6,10,12,30],W=[];
function enumerate(p,left){
 if(left.length){left.forEach((v,i)=>enumerate([...p,v],left.filter((_,j)=>j!==i)));return;}
 let a=p, signs='';
 while(a.length>1)a=a.slice(1).map((x,i)=>{
  const d=x-a[i]; signs+=d>0?'+':d<0?'-':'0';return Math.abs(d);
 });
 if(signs==='-+--+---+-')W.push([p,a[0]]);
}
enumerate([],bag);
for(const [i,j,q] of [[0,4,4],[1,3,4]]){
 let D=new Map();
 for(const [g,y] of W){
  const k=(g[i]+g[j])/2%q;
  if(D.has(k)&&D.get(k)!==y)throw Error('collision');
  D.set(k,y);
 }
 if(D.size!==4)throw Error('missing apex');
}
if(W.length!==5||new Set(W.map(x=>x[1])).size!==4)throw Error(W);
```
The [odd-alphabet theorem](https://github.com/eliottcassidy2000/math/blob/eca95c3c60be163175361c3b8a06456c3789382d/research/project04-native-pair-optimal-universal-nonlinear-compression.md) concerns preserving *all* pair-bank distances; it does not prevent an even-modulus checksum from being best for a particular four-verdict chamber. This is the precise difference between universal compression and a tailored read.
