# Exact one-lie adaptive budgets on all four elliptic optimum boards

[Neményi's product bounds](https://github.com/eliottcassidy2000/math/blob/0b2505235ae1c62747930970b1f2d6cabd6d320b/research/nemenyi-elliptic-one-lie-clean-depth-product-budgets.md) left 97–98 and 299–300 on the two boards with two structured sectors. The lower endpoints are exact. The four labeled budgets are **26, 74, 97, 299**. For the unrestricted board the strategy requires at most three repeats, only on the two singleton physical arcs. It does not provide a one-error strategy with distinct physical arcs on that board.

## The compatibility check that closes the gap

The sector's best clean depth is 11, and its best full one-lie depth is 12. They are attained **by the same decision tree**. That is stronger than having separate trees that attain each minimum. The certificate tracks both budgets (d,c) across every clean/used-lie state (A,B). A full branch always uses one unit of d. A branch with A nonempty is still required to meet c; once A is empty that clean budget is irrelevant. Apply both the ordinary one-error sphere bound (d+1)|A|+|B|≤2^d and the clean bound |A|≤2^c, and try all named queries. The replay finds a joint (12,11) tree in 475 memoized states. By the signed coordinate isometry, the corner inherits the same tree.

## Composition with the same one error

Read each independent free bit twice. If any copies disagree, one extra read resolves it and the one lie has been used. All unfinished registers then use noiseless decoders. Otherwise decode the first structured sector with the joint tree. If it uses 12 reads, the transcript cannot be truthful on that sector: the lie is known to be spent, and the second sector needs only 7 reads. If it uses at most 11, allot 12 to the second sector. The two-sector budget is therefore at most max(12+7,11+12)=23, not 24. Together with 2m free-bit reads this reaches the existing lower bound 2m+11r+1 for r=2. If the lie occurs among the free bits the budget 2m+1+7r is smaller. With one structured sector the same argument yields the previous 26 and 74.

The lower bound uses the clean-depth adversary independently in each factor, then changes the final necessary answer to force one more read. Three ordinary physical representatives per coordinate suffice: after any third read of a coordinate its true value is known, so a further query can be simulated for free. On the unrestricted board only the two singleton arcs lack such copies. Reading them in the free-bit stage confines physical rereads to those arcs and at most three repeat queries. All budgets are for the finite labeled tournament optimum boards, not elliptic rank.

## Exact replay

```js
const W = [];
for (let s=0;s<20;s++) for (const l of [9,10,11]) {
  let x=0; for(let j=0;j<l;j++) x|=1<<((s+j)%20); W.push(x);
}
const full=(1n<<60n)-1n;
const S=Array.from({length:20},(_,i)=>W.reduce((m,w,k)=>m|((w>>i)&1?1n<<BigInt(k):0n),0n));
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
const memo=new Map();
function wins(a,b,d,c,root=false){
  const n=pc(a),j=pc(b);if(n+j<=1)return true;
  if(!d||n*(d+1)+j>2**d||n&&(!c||n>2**c))return false;
  const key=a|(b<<60n)|(BigInt(d)<<120n)|(BigInt(n?c:0)<<125n);
  if(memo.has(key))return memo.get(key);
  const qs=[];
  for(let i=0;i<(root?1:20);i++){
    const a1=a&S[i],a0=a^a1,b1=(b&S[i])|a0,b0=(b&~S[i])|a1;
    const z0=d*pc(a0)+pc(b0),z1=d*pc(a1)+pc(b1);
    if(Math.max(z0,z1)<=2**(d-1))qs.push([Math.max(z0,z1),z0>=z1,a0,b0,a1,b1]);
  }
  qs.sort((x,y)=>x[0]-y[0]);
  for(const [,sw,a0,b0,a1,b1] of qs)
    if(sw? wins(a0,b0,d-1,c-1)&&wins(a1,b1,d-1,c-1):wins(a1,b1,d-1,c-1)&&wins(a0,b0,d-1,c-1)){
      memo.set(key,true);return true;
    }
  memo.set(key,false);return false;
}
const answer=wins(full,0n,12,11,true);console.log(answer,memo.size);
if(!answer)throw Error("joint clean/worst budget not attained");
```
