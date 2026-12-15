# Nine total fixed seams reconstruct a five-label board exactly

A staged bank uses [nine mod-four reads](https://github.com/eliottcassidy2000/math/blob/a9100f0675aa7b7742fcbe5b1ba5ee3334df788f/research/tournament_mod4_five_label_exact_nine_seam_banks_20261215.md) and [one adaptive exact read](https://github.com/eliottcassidy2000/math/blob/82721c532e5098e912ed9d76cfc37c9dc71ceabe/research/tournament-mod4-fixed-integer-seam-budget-five.md). Optimizing the precision and address **jointly** changes the answer: **nine total distinct fixed seams suffice for exact decoding**, and nine is minimal. Among nine-site banks at least six reads must be exact. The counts by number of exact reads 6,7,8,9 are 480,2160,2160,600; zero for fewer. This minimizes sites first, not an arbitrary weighted precision cost.

Here is an optimal bank, specified by its cross-arc masks:
```
exact:  02 03 12 13 ; 01 03 12 23 ; 01 04 13 34
        02 04 23 34 ; 01 02 14 24 ; 13 14 23 24
mod 4:  02 04 12 14 ; 03 04 13 14 ; 01 04 12 24
```

**Exact finite proof.** For each pair of different binary boards compute its ternary agreement word. A seam gets digit 2 if exact sums agree, 1 if they differ by ±4 (only the reduced report agrees), and 0 otherwise. A bank has the same digit order absent < mod-four < exact. It fails exactly when its word lies coordinatewise below at least one pair-agreement word. Mark those words and compute their ternary downward closure. Then inspect every unmarked word for its number of nonzero digits and exact digits. Unlike the staged mod-four test, do not omit the genuine converse collisions. Conversely do not insist that the chosen addresses reduced mod four retain the entire full report; some of their missing directions are captured by exact reads. This is the same quantifier change observed in the Gilbreath apex union: optimize for the desired final result, not for every intermediate report. It does not establish an all-order minimum or bound the infinite prime wall.

~~~js
const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
const S=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){let U=E[i],V=E[j];if(!U.some(x=>V.includes(x)))S.push(E.map(([a,b],k)=>((U.includes(a)&&V.includes(b))||(U.includes(b)&&V.includes(a)))?k:-1).filter(v=>v>=0));}
const A=Array.from({length:1024},(_,x)=>S.map(r=>r.reduce((s,j)=>s+(x>>j&1),0)));
const ALL=32767,bad=new Uint8Array(14348907),pw=Array.from({length:15},(_,i)=>3**i);
for(let x=0;x<1024;x++)for(let y=x+1;y<1024;y++){let k=0;for(let j=0;j<15;j++){let d=A[x][j]-A[y][j];if(d===0)k+=2*pw[j];else if(Math.abs(d)===4)k+=pw[j];}bad[k]=1;}
for(let j=0;j<15;j++){let s=pw[j];for(let b=0;b<bad.length;b+=3*s)for(let i=b;i<b+s;i++){bad[i+s]|=bad[i+2*s];bad[i]|=bad[i+s];}}
let best=16,exact=16,count=0,ex=null,profile={};
for(let k=0;k<bad.length;k++)if(!bad[k]){let x=k,v=0,e=0;for(let j=0;j<15;j++,x=Math.floor(x/3)){v+=x%3!==0;e+=x%3===2;}
 if(v<best){best=v;count=0;profile={};exact=16;ex=null;}if(v!==best)continue;count++;profile[e]=(profile[e]||0)+1;if(e<exact){exact=e;ex=k;}}
console.log({best,exact,count,ex,profile});
if(best!==9||exact!==6||count!==5400||profile[6]!==480||profile[7]!==2160||profile[8]!==2160||profile[9]!==600)throw Error('census mismatch');
~~~
