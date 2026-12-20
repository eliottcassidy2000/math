# Eight distinct contiguous probes are necessary for one bad answer

This resolves the probe-count question left by the [span-18 result](https://github.com/eliottcassidy2000/math/blob/3c3b1facf09543a048ffeeb3dfadf0886fc51ebb/research/euler-pascal-rise-clock-distance-three-span-frontier.md). For the twelve-coordinate marked starting-row parity word at prefix 5,418,153:

- Exactly **eight** fixed distinct interval queries are necessary and sufficient to certify four or more Pascal toggles against one silent error (equivalently two announced erasures).
- There are **881** eight-query banks with no span restriction: **822** use three intervals ending at coordinate 12, **59** use four.
- The unique span-19 bank is followed by a unique **span-25** bank. There are none at spans 20–24. That second bank is [12,12], [9,12], [5,12], [3,3], [1,2], [3,4], [4,6], [1,4].

This gives a real tradeoff: eight probes need span 19, whereas nine suffice at span 18. The matching noisy-interval budget cannot be read from plain rank or from a shortest noiseless bank.

## Terminal-star reduction

Index the binary Pascal involution by 0 through 11, so the marked toggle support is {1,2,3,11}. Removing toggle 11 gives a legal bad word of weight three. The Pascal image of that single removed toggle is supported at coordinate 11 alone: there is no later row in this truncation. Therefore only the twelve suffix probes see this alternative. In the prefix-cut graph they form a star, and **every** distance-three bank must choose at least three of them. This uses a marked terminal coordinate, not a general claim of connectivity in the graph.

Sort all queries by span and then left endpoint. Enumerate the first three particular star edges in this order; no other earlier star edge can be used, but all non-star edges and all later star edges remain eligible. This partitions possible banks without duplication. The three cover masks record bad words hit at least once, twice, and three times. Pruning with r slots left is exact: when r=2 the updated bank with one slot left must have hit every bad word twice, and similarly at r=3. There are no banks with six or seven probes, at any span. Banks with fewer than six are impossible because deletion of two reports leaves fewer than four equations, and their reachable transcript can be realized with at most three columns.

This combines the terminal guard (a named end coordinate), rooted cut geometry (a star of interval probes), and the Ferrers distinction between feasibility and span. The instruments still read binary starting-row parity, not raw prime gaps.

## Replay

```js
const result = (()=>{
const {E,rows,actual}=((()=>{
const pop=x=>{let p=0;while(x){x&=x-1;p++;}return p;};
const pas=y=>Array.from({length:12},(_,i)=>{let v=0;for(let j=i;;j=(j-1)&i){v^=y>>j&1;if(!j)break;}return v<<i;}).reduce((a,b)=>a|b,0);
const actual=pas(2062),bad=Array.from({length:4096},(_,i)=>i).filter(i=>pop(i)<4).map(i=>pas(i)^actual);
const E=[];for(let l=0;l<12;l++)for(let r=l+1;r<=12;r++)E.push({l:l+1,r,w:r-l,m:(1<<r)-(1<<l)});
E.sort((a,b)=>a.w-b.w||a.l-b.l);
const rows=bad.map(u=>E.reduce((s,e,i)=>s|(pop(e.m&u)%2?1n<<BigInt(i):0n),0n));
const keep=rows.filter((r,i)=>!rows.some((q,j)=>i!==j&&(q&r)===q));
return {E,rows,keep,actual};})());
const all=(1n<<299n)-1n;
const hit=E.map((_,i)=>rows.reduce((s,r,j)=>s|((r>>BigInt(i)&1n)<<BigInt(j)),0n));
const star=rows.reduce((a,r)=>{let u=r,c=0;while(u){u&=u-1n;c++;}return c===12?r:a;},0n);
const S=E.map((_,i)=>i).filter(i=>star>>BigInt(i)&1n);
const out=[];
for(let k=6;k<=8;k++){
 let best=999,count=0,calls=0,example=null,total=0,hist={},top=[],shape={};
 function f(I,A,B,C,d,w,arr){
  calls++;
  if(!d){if(C===all){total++;if(w<=25)top.push([w,arr.map(i=>[E[i].l,E[i].r])]);const n=arr.filter(i=>E[i].r===12).length;shape[n]=(shape[n]??0)+1;hist[w]=(hist[w]??0)+1;if(w<best){best=w;count=0;example=arr.map(i=>[E[i].l,E[i].r]);}count++;}return;}
  if(I.length<d)return;
  for(let j=0;j<=I.length-d;j++){
   const i=I[j],e=E[i],z=hit[i];
   
   const a=A|z,b=B|(A&z),c=C|(B&z);
   if(d===3&&a!==all||d===2&&b!==all||d===1&&c!==all)continue;
   f(I.slice(j+1),a,b,c,d-1,w+e.w,[...arr,i]);
  }
 }
 for(let a=0;a<12;a++)for(let b=a+1;b<12;b++)for(let c=b+1;c<12;c++){
  const u=hit[S[a]],v=hit[S[b]],z=hit[S[c]];
  f(E.map((_,i)=>i).filter(i=>!(star>>BigInt(i)&1n)||i>S[c]),u|v|z,(u&v)|(u&z)|(v&z),u&v&z,k-3,E[S[a]].w+E[S[b]].w+E[S[c]].w,[S[a],S[b],S[c]]);
 }
 out.push({k,best,count,calls,example,total,hist,top,shape});
}
return {S:S.map(i=>[E[i].l,E[i].r]),out};
})();
if (String(result.out.map(z=>z.total))!=="0,0,881") throw Error("count");
const x=result.out[2];
if (String(Object.keys(x.hist).slice(0,2))!=="19,25" ||
    x.hist[19]!==1 || x.hist[25]!==1 ||
    x.shape[3]!==822 || x.shape[4]!==59) throw Error("spectrum");
```
