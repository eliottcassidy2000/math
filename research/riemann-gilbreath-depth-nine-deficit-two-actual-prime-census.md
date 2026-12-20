# Actual-prime endpoint census for depth nine and deficit two

[The arithmetic wheel](https://github.com/eliottcassidy2000/math/blob/2b35ba9f1c726a1dd890d1dd51a6be4450830f82/research/euler-gilbreath-depth-nine-deficit-two-mod-three.md) allows endpoint score 6 at depth nine and deficit two. In the actual consecutive odd-prime sequence through **100,000,000**, the exact record is only **2**.

The first attaining block is
```
20028661,20028667,20028677,20028683,20028689,20028691,
20028707,20028709,20028713,20028719,20028727.
```
The raw half-gaps are (3,5,3,3,1,8,1,2,3,4). Subtract one at each base site as in the cited wheel model: the normalized cap is M=7 and the apex is 5=M−2. Its endpoint score relative to {0,M} is min(2,3)=2. The earlier first record of score 1 is at start 14713. This census puts no extra raw cap on the scanned prime windows: at each window the cap is its attained maximum half-gap minus one. It does not rule out higher scores above 100 million or assert a Gilbreath wall statement.

```js
function run(N){
const a=new Uint8Array((N>>1)+1);for(let p=3;p*p<=N;p+=2)if(!a[p>>1])for(let j=p*p;j<=N;j+=2*p)a[j>>1]=1;
const g=new Int32Array(10),tmp=new Int32Array(10);let idx=0,prev=3,best=-1,records=[],hits=[];
for(let p=5;p<=N;p+=2)if(!a[p>>1]){
g[idx%10]=(p-prev)/2;idx++;prev=p;if(idx<10)continue;
const l=g[idx%10],r=g[(idx+9)%10]; if(Math.min(l-1,r-1)<best)continue;
let H=0; for(let j=0;j<10;j++)H=Math.max(H,g[(idx+j)%10]);
const score=Math.min(l-1,r-1,H-l,H-r);if(score<best||H<3)continue;
for(let j=0;j<10;j++)tmp[j]=g[(idx+j)%10];for(let m=9;m>=1;m--)for(let j=0;j<m;j++)tmp[j]=Math.abs(tmp[j]-tmp[j+1]);if(tmp[0]!==H-3)continue;
const gaps=Array.from({length:10},(_,j)=>g[(idx+j)%10]);const rec={H,score,start:p-2*gaps.reduce((s,v)=>s+v,0),end:p,gaps};
if(score>best){best=score;records.push(rec);}
if(score===6)hits.push(rec);
}
return {best,records,hits};}
const t=run(100000000);
if(t.best!==2 || t.records.at(-1).start!==20028661)throw Error("record");
console.log(t.records);
```

The odd-indexed sieve gives the actual consecutive primes. The sole pruning rules use upper bounds on the endpoint score, so they cannot discard an improvement. In particular this separates an all-prime-admissible optimal tape from the best observed consecutive-prime tape.
