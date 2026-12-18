# A same-area chord exchange changes the Hamilton count by exactly two

The [nested first-cell gap](https://github.com/eliottcassidy2000/math/blob/924ae3101f5ab401662726bb65489652df206b0d/research/chord-arc-chan-pak-first-cell-exponential-gap.md) is of order √H. It does not survive even a very small non-nested move. For every **even integer radius R=2n≥6**, two Young diagrams of the same area, each only two cells larger than the full-chord staircase, give one-apex tournaments with exactly **two** Hamilton paths' difference. No spine size change or second hub is needed for this particular spacing result.

## Pair interaction on the first layer

Index rows and columns by positive integers, with staircase i+j≤R. Each first-layer interior cell (i,R+1−i), 2≤i≤R−1, corresponds to an adjacent swap 01→10 in the binary boundary word. The swaps are disjoint, and their positions k_i=2(i−1) are two apart per successive row (one-based). All their cells are in the disk for R≥3, since the largest squared distance in this interior first layer is 4+(R−1)^2≤R².

Let A_i=(4^(i−1)+4^(R−i)−2)/3 be the single-cell change on the original staircase. For a first-layer subset I the exact count is the chord count plus
```
Σ_(i∈I) A_i + Σ_(i<j in I) J(2(j−i)),
J(2)=2,  J(d)=2^(d−2) for even d≥4.
```
In particular there is no third-order correction. To see this, use the [local increment formula](https://github.com/eliottcassidy2000/math/blob/07a94f16bcc4b5ca405c321ffc8776816bab2be3/research/chorded-gauss-cap-one-apex-hamilton-and-long-collatz-joins.md): a swap at k gains 2(1+floor(L/2)+floor(M/2)), where L and M are its left binary context and complemented right context, with nearest bit least significant. Dropping the nearest bit is purely linear in all other digits. A prior disjoint swap at distance d≥4 moves a 1 one place farther from k in the relevant context, so its contribution to this gain is 2^(d−2). At d=2 the closer bit is dropped and only the next bit contributes, giving 2. Each context digit is changed by at most one of the other swaps; this proves additivity of the pair interactions.

Now fix the common cell in row n−1, and exchange the cell in row n for its transpose in row n+1. The singleton costs of the exchanged cells agree, and their distances in word positions to the common swap are 2 and 4. So the exact changes relative to the chord count are (85·4^(n−2)+2)/3 and (85·4^(n−2)+8)/3, differing by two. This is the smallest possible nonzero difference within this family, since each single move has even increment. At radius 6 the chord count is 459, and the equal-area boards give 573 and 575. At radius 8 the corresponding pair is 7741 and 7743.

This answers the proposed exchange test while leaving the nested gap intact: neither count is close to the base chord count. It does not show that a prescribed odd target occurs, let alone cofinite coverage in [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf).

```js
function H(R, mark) {
 let cols=R-1,w=[];
 for(let i=1;i<R;i++){
  const len=R-i+(mark.includes(i)?1:0);
  while(cols>len){w.push(0);--cols;} w.push(1);
 }
 while(cols--)w.push(0);
 let h=0n,a=0n,b=0;
 for(const x of w){if(x&&!b)h++;if(!x)h+=a;a=2n*a+BigInt(x);b=x;}
 return h+BigInt(!b);
}
for(let R=6;R<=100;R+=2){
 const n=R/2,h=H(R,[]),a=H(R,[n-1,n]),b=H(R,[n-1,n+1]);
 if(b-a!==2n||a-h!==(85n*4n**BigInt(n-2)+2n)/3n)throw Error(R);
}
for(let R=3;R<=12;R++)for(let s=0;s<1<<(R-2);s++){
 const I=Array.from({length:R-2},(_,i)=>i+2).filter((x,i)=>s>>i&1);
 let d=0n;
 for(let i=0;i<I.length;i++){
  d+=(4n**BigInt(I[i]-1)+4n**BigInt(R-I[i])-2n)/3n;
  for(let j=i+1;j<I.length;j++){const gap=I[j]-I[i];d+=gap===1?2n:1n<<BigInt(2*gap-2);}
 }
 if(H(R,I)-H(R,[])!==d)throw Error([R,s]);
}
```
