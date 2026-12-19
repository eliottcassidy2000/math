# Smallest parity tapes defeating every t-push cap-two controller

By the [Pascal collision criterion](https://github.com/eliottcassidy2000/math/blob/7a4870590e84e764a1e9c19cad00986aefc88e7c/research/gauss-gilbreath-run-control-collision-pascal-divisibility.md), the cap-two entrance parity defeats every t-step control exactly if the signatures of its even-run starts exhaust F₂[x]/(1+x)^t. Take the whole parity fiber so all these runs vary. The shortest widths for t=1,2,3,4 are **3,9,17,37**. In particular merely counting the runs (minimum width 31 at t=4) misses six necessary cells.

Here is a finite-state shortest-path certificate, not enumeration of parity tapes. Let M be the least power of two ≥t, and use the coordinate y=1+x. The signature is the prefix sum of x^j over the odd sites, computed mod y^t. Keep the signature s, the next exponent j mod M (since x^M=1), the last bit b, and the set m of signatures already seen at an even-run start. An appended 1 updates s by x^j. An appended 0 adds s to m only when the previous bit is 1; initialize b=1 to allow an initial zero. Both edges cost one. Breadth-first search is exact because all future signature updates depend only on this state. Reconstructing the first full-set state gives, for t=4, 0101010010010101001001010100100101010.

```js
for(let t=1;t<=4;t++){
 let M=1;while(M<t)M*=2;
 const B=1<<t, U=1<<B, stride=2*M*B;
 const powers=[1];for(let i=1;i<M;i++)powers.push((powers[i-1]^(powers[i-1]<<1))&(B-1));
 const enc=(m,s,j,b)=>m*stride+2*(s*M+j)+b;
 const prev=new Int32Array(U*stride);prev.fill(-1);
 const queue=new Uint32Array(U*stride);let end=1;queue[0]=enc(0,0,0,1);prev[queue[0]]=-2;
 let word="";
 for(let v=0;v<end;v++){
   let k=queue[v], b=k%2,j=(k>>1)%M,s=(k/(2*M)|0)%B,m=k/stride|0;
   if(m===U-1){while(prev[k]>=0){word=(k%2)+word;k=prev[k];}break;}
   for(let bit=0;bit<2;bit++){
     const l=enc(!bit&&b?m|(1<<s):m,bit?s^powers[j]:s,(j+1)%M,bit);
     if(prev[l]===-1){prev[l]=k;queue[end++]=l;}
   }
 }
 if(word.length!==[3,9,17,37][t-1])throw Error(word);
}
```

This is an exact small-scale adversarial budget for the synthetic cap-two controller, not a statement that these parity tapes arise at the prime-2 anchor. The two registers are named: Pascal phase tracks where a future 1 acts, while the visited-set tracks which control words have already been defeated.
