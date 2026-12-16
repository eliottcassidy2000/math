# Sharp disjoint three-, four-, and five-arm diamonds in the original width-eight chart

The [two-arm theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/be85b422d40f61c75dbffd79118dc7f78c4c7c24/concepts/guarded-computation/gilbreath-disjoint-diamond-sharp-chart-and-infinite-packing.md) uses the literal C=10, K=40 chart with a common stem (50,10)^4,210^8. Fix it. Each arm has exactly two blocks, uses only legal full (F, mark 90 mod 120) or alternating (A, mark 50 mod 120) blocks, and has marks e>420 and f>2e. All arms share one integer endpoint and pass every wheel as a union with the stem. The cap is the largest gap across all arms. In the disjoint problem every interior address belongs to exactly one arm. If r arms are disjoint their union has 18+15r addresses.

| Arms | Cap with interior overlaps allowed | Cap with disjoint interiors | Endpoint of the unique disjoint optimum |
|---|---:|---:|---:|
| 2 | 3,770 | 22,610 | 107,520 |
| 3 | 5,930 | 59,010 | 482,400 |
| 4 | 31,130 | 142,730 | 1,105,440 |
| 5 | 67,250 | 284,690 | 1,935,360 |

For three arms the disjoint optimum is FF(10290,49770), FF(13650,46410), AF(2090,59010). For four it is FA(66570,142730), AF(11690,132090), AF(30170,122850), AF(40250,117810). For five it is FA(99330,284690), AF(770,241290), AF(7490,237930), AF(19250,232050), AF(44450,219450).

The original two-arm scan uses endpoint equality between a pair. Here each legal path is catalogued once, with its exact 15 interior addresses and its omission masks. Bucket by integer endpoint; inside one bucket backtrack over subsets. In the disjoint case reject an actual integer collision. In both cases intersect the omitted-residue masks, not just pairwise compatibility. An empty mask cannot be restored, so this enumerates every feasible set under the cap. The scan at the exhibited cap proves minimality and uniqueness where stated, since it enumerates all lower caps simultaneously. Mod 2 and 3 are automatic in this chart. Larger primes than 18+15r have too few addresses to fill their wheel. The replay reports a cap without making a claim about how a longer path would behave.

## A direct all-r construction in exactly the same fixed chart

This gives existence for every finite r even without using an adaptive omission bank or changing the stem. Let P be the product of primes from 7 through 18+15r, and L=120P. Select E in [8rL,(8r+1)L) and F in [4E,4E+L) both divisible by P and congruent to 90 mod 120. For j=0,…,r−1 choose the full/full arm (E+jL,F−jL). The endpoint is independent of j and F−jL>2(E+jL). Mod P every arm stays at the common seam. The stem passes primes 7,11,13,17 (their occupied counts are 6,9,11,11 respectively); it has at most 17 addresses so passes every higher prime. Mod 2,3,5 all added full steps are zero and the stem already has an omission. Primes beyond the address bound also pass.

For the first block, different j give different values inside each numbered slot. Slots 1 through 8 lie in disjoint intervals because the largest first mark is less than 8/7 of the smallest. In the second block, count slots backwards from the common endpoint, at distances j' times the second mark, j'=1,…,7. These intervals likewise separate (the largest second mark is less than 7/6 of the smallest). No cross-block collision is possible: the latest first-block end is at most 8E+8(r−1)L from the stem, while the earliest first interior address of any second block is 8E+F. This is a literal disjoint construction with cap O(rP), not an estimate of the optimum.

The cap comparison measures the cost of disjoint actual addresses, not pairwise CRT consistency and not consecutive-prime transfer. The latter cannot hold simultaneously for disjoint interiors.

## Replay

```js
function solve(H,R,disjoint){
const prefix=[0,50,60,110,120,170,180,230,240,450,660,870,1080,1290,1500,1710,1920];
const primes=[5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97].filter(p=>p<=18+15*R);
const allbits=primes.map(p=>(1n<<BigInt(p))-1n);
const prefixbits=primes.map((p,i)=>prefix.reduce((b,x)=>b|1n<<BigInt(x%p),0n));
const code=(x,g)=>(x?'A':'F')+g;const mark=i=>i?50:90;
const tab=primes.map((p,k)=>Array.from({length:4},(_,w)=>Array.from({length:p*p},(_,n)=>{
 let x=1920,b=prefixbits[k],e=Math.floor(n/p),f=n%p;
 for(const [type,mark] of [[w>>1,e],[w&1,f]])for(let i=0;i<8;i++){x=(x+(type&&i%2?10:mark))%p;b|=1n<<BigInt(x);}
 return allbits[k]^b;
})));
const list=[];for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let e=mark(i)+120*Math.ceil((421-mark(i))/120);e<=H/2;e+=120)for(let f=mark(j)+120*Math.ceil((2*e+1-mark(j))/120);f<=H;f+=120){
 const masks=[];
 for(let k=0;k<primes.length;k++){const p=primes[k],q=tab[k][2*i+j][(e%p)*p+f%p];if(!q)break;masks.push(q);}
 if(masks.length<primes.length)continue;
 let x=1920,a=[];
 for(const [type,mark] of [[i,e],[j,f]])for(let k=0;k<8;k++)a.push(x+=type&&k%2?10:mark);
 if(!list[x])list[x]=[];list[x].push([a.slice(0,-1),masks,code(i,e),code(j,f),f]);
}
let best=H,out=[];
for(let x=0;x<list.length;x++){const A=list[x];if(!A||A.length<R)continue;const recur=(start,chosen,bits,S,h)=>{
 if(chosen.length===R){if(h<best){best=h;out=[]}out.push([x,chosen.map(a=>a.slice(2,4))]);return false;}
 for(let j=start;j<=A.length-(R-chosen.length);j++){
  const a=A[j];if(a[4]>best||(disjoint&&a[0].some(z=>S.has(z))))continue;
  const T=bits.map((b,k)=>b&a[1][k]);if(T.some(b=>!b))continue;
  for(const z of a[0])S.add(z);chosen.push(a);if(recur(j+1,chosen,T,S,Math.max(h,a[4])))return true;chosen.pop();for(const z of a[0])S.delete(z);
 }
};
 if(recur(0,[],allbits,new Set,0))break;
}
return [out.length?best:null,out];
}
const dis=[22610,59010,142730,284690], loose=[3770,5930,31130,67250];
const expectedOne=[107520,482400,1105440,1935360];
for(let k=2;k<=5;k++){
 const i=k-2,A=solve(dis[i],k,true),B=solve(loose[i],k,false);
 if(A[0]!==dis[i]||A[1].length!==1||A[1][0][0]!==expectedOne[i]||B[0]!==loose[i])throw Error("sharp cap");
}
```
