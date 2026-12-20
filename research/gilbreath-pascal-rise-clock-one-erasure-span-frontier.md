# An erased interval costs either one extra probe or one extra unit of span, not both

For the actual 12-bit starting-row parity word of the long row-174 plateau at prefix 5,418,153, let an instrument return the XOR of a contiguous interval. Fix the instrument bank before the reads, forbid rereading an interval, and allow one announced erasure. The decision is one-sided: certify that the Pascal toggle word has at least four toggles; the bank need not distinguish all positive words.

* Five is the minimum number of probes. The least total span with five is **24**, attained by 12 banks.
* **11** is the minimum total span with any number of distinct probes. It occurs at six, seven and eight probes, with respectively 2, 8 and 4 banks. The least-count way to reach it uses six probes.
* With no erasure, the previous optimum was four probes of total span five.

A five-probe example (intervals inclusive) is [1,2], [3,3], [4,4], [5,12], [1,12], with responses 1,1,1,1,0. Their XOR is zero, so any deleted answer is recoverable. All 12 minimum-span five-probe banks are cycles in the graph on the 13 prefix cuts, where [l,r] is edge {l−1,r}: the five intervals XOR to zero and no proper subset does. Each must cross every cut between endpoints 0 and 12 at least twice, and each crosses it exactly twice at equality. This is the named end-point version of the interval-bank crossing argument. The six-probe winner [3,3], [4,4], [12,12], [1,2], [11,12], [1,4] has answers 1,1,0,1,1,1. It does not reconstruct every erased answer; it separates the marked transcript from all bad words. In prefix-cut language the whole protection need not come from cycles. For example, [12,12] and [11,12] are both bridges.

Proof of the count and lower bound: let d be the 12-bit toggle vector, x=P d for the binary Pascal involution, and d*=2062 with 1-based support {2,3,4,12}. There are 299 bad d of weight at most three. To withstand an announced erasure every bad d must differ on at least two queried responses. This is a double-cover instance, not a full reconstruction or decoding problem. Four probes cannot work: after deleting one there are only three equations, whose reachable transcript has a solution on at most three columns, by taking a column basis.

The replay enumerates banks in order of nondecreasing individual length. It prunes whenever the length budget cannot fit the remaining intervals, and with only one slot left every bad word must already have been excluded at least once. For five probes a witness at cost 24 suffices to cap the search. For six or more a witness at cost 11 caps the search, and twelve or more intervals necessarily cost more than 11. The two bitsets in the replay preserve coverage once and twice separately, as in the atlas's distinction between overlap and scalar totals.

```js
const result = (function(){
 const pop=x=>{let p=0;while(x){x&=x-1;p++;}return p;};
 const pas=y=>Array.from({length:12},(_,i)=>{let v=0;for(let j=i;;j=(j-1)&i){v^=y>>j&1;if(!j)break;}return v<<i;}).reduce((a,b)=>a|b,0);
 const actual=pas(2062), bad=Array.from({length:4096},(_,i)=>i).filter(i=>pop(i)<4).map(i=>pas(i)^actual);
 const E=[];for(let l=0;l<12;l++)for(let r=l+1;r<=12;r++){let m=(1<<r)-(1<<l),b=0n;bad.forEach((u,i)=>{if(pop(u&m)%2)b|=1n<<BigInt(i);});E.push({l:l+1,r,w:r-l,b,m});}
 E.sort((a,b)=>a.w-b.w||a.l-b.l);
 const all=(1n<<299n)-1n;
 const result=[];
 for(let k=5;k<=11;k++){
 let best=k<=5?24:11, sample=[],count=0,calls=0;
 function f(i,a,b,d,w,arr){
  calls++;
  if(!d){if(b===all){if(w<best){best=w;sample=[];count=0;}if(w===best){count++;if(sample.length<25)sample.push(arr.map(j=>[E[j].l,E[j].r,pop(E[j].m&actual)%2]));}}return;}
  if(i>E.length-d||w+d*E[i].w>best)return;
  for(let j=i;j<=E.length-d&&w+d*E[j].w<=best;j++){
   const z=E[j].b,n=a|z,p=b|(a&z);
   if(d===2&&n!==all)continue;
   if(d===1&&p!==all)continue;
   f(j+1,n,p,d-1,w+E[j].w,[...arr,j]);
  }
 }
 f(0,0n,0n,k,0,[]);result.push({k,best,sample,count,calls});
 }
 return {actual,result};
})()
const frontier = result.result.map(z => [z.k,z.best,z.count]);
if (JSON.stringify(frontier) !== JSON.stringify([
 [5,24,12],[6,11,2],[7,11,8],[8,11,4],[9,11,0],[10,11,0],[11,11,0]
])) throw Error("frontier"); // For zero counts, 'best' is only the search cap.
const five = result.result[0].sample;
for (const bank of five) {
 const degree = Array(13).fill(0);
 for (const [l,r] of bank) {degree[l-1]++; degree[r]++;}
 if (degree.filter(Boolean).length!==5 || degree.some(d=>d!==0&&d!==2))
  throw Error("cycle");
}
```

The three transfers are prefix-cut cycle relations (root-normalized binary comparisons), the interval-bank crossing charge (Ferrers schedule), and decision versus exact recovery (marked local gluing). Neither binary parity queries on a previously binary row nor this finite erasure model certify the underlying prime-gap tape from a new raw wheel.

[No-erasure interval census](https://github.com/eliottcassidy2000/math/blob/2b64b507aad258960f3a85c3508f9c66cebba1e3/research/euler-pascal-rise-clock-contiguous-four-query-optima.md) · [Observation and gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md)
