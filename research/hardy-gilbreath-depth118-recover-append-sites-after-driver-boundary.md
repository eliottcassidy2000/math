# Recover the short append after recovering its integer drivers

The [post-giant polynomial code](https://github.com/eliottcassidy2000/math/blob/e57fad65e3d679e16c07206d19226d747652f863/research/hardy-gilbreath-depth118-post-giant-invertible-polynomial-code.md) recovers the full integer driver boundary c. It cannot in general recover the append itself. Here is the exact inverse census and named-offset read budget on [Hadamard's 24-site bank](https://github.com/eliottcassidy2000/abstract-structures/blob/c7f44c414ef75b169faa985a642c4f5509413d7c/abstract-concepts/gilbreath-depth118-irregular-launch-exact-small-window-frontier.md). The whole c is assumed available, not just its parity.

| Appended marks | Is final offset known? | Distinct fibers | Largest fiber | Least fixed offset reads | Least adaptive worst case |
|---:|:---|---:|---:|---:|---:|
| 4 | no | 8490 | 9 | 3 | 3 |
| 4 | yes | 10445 | 3 | 2 | 2 |
| 6 | no | 80911 | 37 | 5 | 4 |
| 6 | yes | 117640 | 11 | 4 | 3 |

A named-offset read gives the exact value at an identified rank in the sorted offset list. In particular, knowing the terminal span is not enough. For c=(16,5,3,2,1,1) and terminal offset 132, eleven lists are possible, including (32,54,60,72,102,132) and (32,54,72,104,114,132). And c=(7,4,4,3,2,1) alone permits both a span-36 list (14,20,26,30,32,36) and a span-144 list (14,36,74,110,132,144). Every one of these lists is admissible in the finite offset sieve, not asserted prime-realizable.

The inverse mechanism is explicit. On extending a fixed half-gap prefix x₁,...,x_k, compute its right boundary b_0,...,b_(k−1). The new half-gap X folds in sequence through |X−b_0|,... to give the specified c_k. Reverse each fold by taking both nonnegative preimages b_j±y. The bank then checks the next physical offset. This makes the loss of information the sign choices in the original absolute-difference folds, not an ambiguity in the post-giant polynomial reads.

For the census below we use the independently enumerated forward grouping. The fixed lower bound comes from pairs differing at just one unread offset (a separate pair for every position; first offset is already 2c₀). For feedback a read partitions a fiber by its exact answer; the optimum is one plus the best maximum child depth. Queries giving only one child can be discarded. Reuse is useless with exact answers.

```js
const sites=[6,14,20,26,30,32,36,54,56,60,72,74,86,90,92,96,102,104,110,114,116,132,134,144];
const target=["8490,9,3,3","10445,3,2,2","80911,37,5,4","117640,11,4,3"];
const pc=x=>{let c=0;for(;x;x&=x-1)++c;return c};
for(const h of [4,6])for(const end of [0,1]){
 const groups=new Map(), Q=(1<<(h-end))-2;
 function visit(p,k){
   if(p.length<h){for(;k<=sites.length-h+p.length;k++)visit([...p,sites[k]],k+1);return}
   let x=p.map((a,i)=>(a-(p[i-1]||0))/2),c=[];
   while(x.length){c.push(x[0]);x=x.slice(1).map((a,i)=>Math.abs(a-x[i]));}
   const key=c.join()+(end?":"+p.at(-1):"");
   if(!groups.has(key))groups.set(key,[]);groups.get(key).push(p);
 }
 visit([],0);
 let large=0,adaptive=0,forced=0;
 for(const A of groups.values()){
   large=Math.max(large,A.length);
   if(A.length===1)continue;
   for(let i=1;i<A.length;i++)for(let j=0;j<i;j++){
    let d=0;for(let q=1;q<h-end;q++)if(A[i][q]!==A[j][q])d|=1<<q;
    if(pc(d)===1)forced|=d;
   }
   const memo=new Map();
   function opt(B,left){
    if(B.length===1)return 0;
    const key=B.join()+":"+left;if(memo.has(key))return memo.get(key);
    let best=h;
    for(let q=1;q<h-end;q++)if(left>>q&1){
      const parts=new Map();
      for(const i of B){let t=A[i][q];if(!parts.has(t))parts.set(t,[]);parts.get(t).push(i);}
      if(parts.size>1)best=Math.min(best,1+Math.max(...[...parts.values()].map(b=>opt(b,left^(1<<q)))));
    }
    memo.set(key,best);return best;
   }
   adaptive=Math.max(adaptive,opt(A.map((x,i)=>i),Q));
 }
 if(forced!==Q||[groups.size,large,pc(forced),adaptive].join()!==target[(h-4)+end])throw Error([h,end]);
}
```

This is a different recovery layer from the [integer-versus-parity floor](https://github.com/eliottcassidy2000/abstract-structures/blob/cc6f2e6e381268feefb7aaab8b2fd1537739eb77/abstract-concepts/gilbreath-depth118-sharp-short-append-reduction-and-parity-alias.md), and also from [the retained giant's signed losses](https://github.com/eliottcassidy2000/math/blob/75d52c3942cb09ad9210ac1d63a28840010a5b37/research/hardy-gilbreath-depth118-signed-transport-after-giant.md). It recovers actual offsets on a finite design bank, not the leading Gilbreath wall.
