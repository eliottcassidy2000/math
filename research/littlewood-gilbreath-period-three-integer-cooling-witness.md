# An exactly M-step integer cooling witness on the three-site clock

Use the [binary/odd lane update](./littlewood-gilbreath-depth122-binary-lane-exact-xor-and-gated-odd-lane.md) with the period-three binary gate word (1,0,1). An explicit family with integer height cap M≥2 first cools after exactly **M double steps**, when the whole three-periodic odd lane becomes binary. Among all three-periodic initial odd lanes this is also the exact worst time at every cap up to 100. The uniform all-cap upper bound M is not claimed.

Track heights in coordinates moving by one site per double step; the gate word is then stationary. With h(x,y)=|x−y|−2 if one argument is zero and the other is at least two, and h(x,y)=|x−y| otherwise, the update is

    F(a,b,c)=(h(b,c), h(c,a), |a−b|).

The witness starts from (0,M,1), which maps to A(M)=(M−1,1,M). Put B(j)=(j,1,j−1). For j≥2,

    F(A(j)) = B(j−1),     F(B(j)) = A(j−1).

Both families have maximum j. Hence after the first step the maximum falls by exactly one per step until it reaches 1 at time M, and was greater than 1 at every prior time. The hot site can move. In particular no argument can yield a uniformly faster global cooling rate on this periodic gate merely by imposing periodicity on the height lane.

The [three-gate transfer result](https://github.com/eliottcassidy2000/abstract-structures/blob/f57208b549d40f38011906359c297ae9ec834606/concepts/local-update-global-read/gilbreath-three-gates-exact-integer-maximum-transfer.md) supplies an all-height block upper bound; the witness below that bound prices an actual trajectory rather than a least-cost path. The exact three-periodic worst-time census at caps 2,…,100 enumerates 101³ initial height triples. It memoizes the time to binary under the time-three return, after checking the first three intermediate rows. A return that stays hot is checked to have strictly smaller maximum, so the memoization is a finite exact recurrence. This is a synthetic model, not a prime input or a certificate on the prime-2 wall.

```js
function scan(M){
 const K=M+1,V=new Uint16Array(K**3);const e=[[1,0,1],[1,1,0],[0,1,1]];
 function step([a,b,c],t){const v=[a,b,c], w=e[t];return v.map((x,i)=>{const j=(i+1)%3,y=v[j],d=Math.abs(x-y);return w[j]&&!Math.min(x,y)&&d>=2?d-2:d;});}
 const worth=x=>Math.max(...x)>1;
 function rec(x){if(!worth(x))return 0;let k=(x[0]*K+x[1])*K+x[2];if(V[k])return V[k];let y=x;for(let t=0;t<3;t++){y=step(y,t);if(!worth(y))return V[k]=t+1;}
 if(Math.max(...y)>=Math.max(...x))throw Error('no drop');return V[k]=3+rec(y);}
 let ans=[];for(let m=0;m<=M;m++){let best=0,wit;for(let a=0;a<=m;a++)for(let b=0;b<=m;b++)for(let c=0;c<=m;c++){if(Math.max(a,b,c)!==m)continue;let v=rec([a,b,c]);if(v>best){best=v;wit=[a,b,c];}}ans.push([m,best,wit]);}return ans;}
const A=scan(100);
if(A.some(([m,t])=>m>=2&&m!==t))throw Error("bound mismatch");
console.log(A.at(-1));
```
