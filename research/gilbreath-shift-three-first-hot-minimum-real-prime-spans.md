# Exact minimum prime spans for simultaneous first hits at shift three

The [shift-one and shift-two exclusions](littlewood-gilbreath-translated-first-hot-cone-span-42.md) make three the first possible spatial displacement for coincident first hot depths r≥3. “First” here ignores row zero: both columns must be binary at positive depths below r and have height at least two at r. On actual consecutive odd-prime blocks, the exact minimum spans at this displacement are:

| First depth | Minimum span | First prime of a realizing block | Half-gap word | Positive-depth histories |
|---:|---:|---:|---|---|
| 3 | 42 | 20,176,327 | 3,2,1,5,4,5,1 | 1,0,3 / 1,0,3 |
| 4 | 58 | 9,214,968,751 | 5,4,6,3,3,2,1,5 | 1,1,0,2 / 0,1,1,2 |
| 5 | 52 | 19,634,039,797 | 2,3,1,5,4,3,2,1,5 | 1,1,1,0,2 / 1,0,0,0,3 |

The greater depth 5 takes *less* span than depth 4. At depth 5 it also uses no full gap above 10 and only two above eight. Equal first depths need not give equal heights, as the pair 2 versus 3 shows.

**Minimum proof.** There are r+4 positive half-gaps. Enumerate their compositions with sum at most half the claimed minimum, pruning if partial sums exhaust residues mod 3,5,7. These are the only odd primes that can be exhausted by at most ten sites. A start above 7 cannot evade these exclusions; direct consecutive-prime replay at starts 3,5,7 has no witness at these depths. The depth-3 wheel leaves two minimizing words, as in the earlier bound. At depths 4 and 5 it leaves exactly one each, the respective words shown. Trial division verifies all required primes in the displayed realizations and furnishes a divisor at every unmarked interior site. Thus the lower and upper bounds meet without any prime-tuple assumption.

For the depth-5 word, the required prime offsets are 0,4,10,12,22,30,36,40,42,52. A fixed divisor certificate for all odd interlopers is:
```
3:  2,8,14,20,26,32,38,44,50
5:  18,28,48
7:  6,34
11: 24,46
31: 16
```
This is one shared start class modulo 2·3·5·7·11·31, not independent choices for each offset. It only asserts compositeness in that class, not primality at every translate. Advancing the window by three primes, rather than translating all prime values by a fixed integer, is essential to this comparison. None of these blocks begins at prime 2.

## Replay

```js
function find(r,B,C,K){
 const a=[],qm=[3,5,7],ans={};let m=B+1,checked=0;
 function dfs(s,bits,nlong){if(s>m)return;
  if(a.length===r+4){
   checked++;let b=a.slice(),L=[],R=[];
   for(let d=1;d<=r;d++){b=b.slice(1).map((v,i)=>Math.abs(v-b[i]));L.push(b[0]);R.push(b[3]);if(d<r&&(b[0]>1||b[3]>1))return;}
   if(L.at(-1)<2||R.at(-1)<2)return;
   if(s<m){m=s;for(const k in ans)delete ans[k];}
   if(s===m)ans[a.join(",")]=[L,R];return;
  }
  let room=r+3-a.length;
  for(let x=1;x<=C&&s+x+room<=Math.min(B,m);x++){
   if(nlong+(x>4)>K)continue;const u=s+x;
   const g=bits.map((v,j)=>v|(1<<(u%qm[j])));
   if(g.some((v,j)=>v===(1<<qm[j])-1))continue;
   a.push(x);dfs(u,g,nlong+ +(x>4));a.pop();
  }
 }
 dfs(0,[1,1,1],0);
 return {r,B,C,K,min:2*m,ans,checked};
}
function least(n){for(let d=2;d*d<=n;d++)if(n%d===0)return d;return n;}
const data=[
 [3,42,20176327,[3,2,1,5,4,5,1],2],
 [4,58,9214968751,[5,4,6,3,3,2,1,5],1],
 [5,52,19634039797,[2,3,1,5,4,3,2,1,5],1]
];
for(const [r,span,start,word,k] of data){
 const a=find(r,span/2,span/2,r+4);
 if(a.min!==span||Object.keys(a.ans).length!==k||!a.ans[word.join()])throw Error("min");
 const O=[0];for(const h of word)O.push(O.at(-1)+2*h);
 for(let j=0;j<=span;j++)if((least(start+j)===start+j)!==O.includes(j))throw Error("block");
}
const P=[];for(let i=3;i<150;i+=2)if(least(i)===i)P.push(i);
for(let j=0;P[j]<=7;j++)for(let r=3;r<=5;r++){
 let a=P.slice(j+1,j+r+5).map((x,k)=>(x-P[j+k])/2);
 for(let d=1;d<=r;d++)a=a.slice(1).map((x,k)=>Math.abs(x-a[k]));
 if(a[0]>=2&&a[3]>=2)throw Error("exceptional start");
}
```
