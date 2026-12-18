# Fifty-eight isolated marks determine the optimal ten-cube board

The [63-mark filter](https://github.com/eliottcassidy2000/math/blob/60065a592d57100cc66456a6c78c4a1674b910ea/research/weil-ten-cube-sixty-three-mark-reconstruction.md) can admit stray addresses after two marks disappear. But any **58 of the 64 isolated marks** still determine the board among the [optimal 80-center ten-cube boards](https://github.com/eliottcassidy2000/math/blob/2193413710014f91d2538ab2ea3ea871a89ebfc8/research/weil-split-witt-ten-cube-optimal-contact-orbit.md). Restoring the 40-center quota on each parity shore eliminates the false candidates that the local filter alone cannot reject.

Fix a representative board U with its two shores and isolated mark set I. Any outside word proposed in a different board forbids the marks in I at distance one or two from it; every such blocker must be among the missing marks. Also any new word in one shore forces out its old same-parity words at distance two. Thus if a different optimal board contains 58 of the original marks **as marks**, some nonempty set R of outside words in one parity must satisfy all three necessary conditions:
1. The words of R are pairwise at distance at least four.
2. The union of their marked blockers has size at most six.
3. The union of their same-parity conflicts has size at most |R|, since both shores before and after replacement have size forty.

The replay exhausts these conditions on each parity independently. For e=6 it visits 136,123 nodes and finds no such R. No generation of candidate 80-center boards or assumptions about their contact arrangements are needed beyond the observed isolation and the equal shore sizes. The unique-board decoding is information-theoretic, rather than the simpler distance-only filter. In particular the binary isolated-mark bitmaps of distinct optimal boards differ in at least 14 addresses, enough for six arbitrary false presence/absence bits, or three two-bit mark substitutions. This is not a claim that the lower bound 14 is attained.

## Exact replay

```js
const U=[[0,63,85,90,99,142,147,184,201,228,267,278,293,332,377,413,418,455,464,510,519,537,554,621,624,673,694,706,732,763,819,828,833,863,870,900,922,943,1000,1013],[41,518,800,781,302,133,684,651,392,419,28,565,50,273,794,656,191,436,953,919,100,584,79,322,875,234,743,493,961,974,638,595,376,852,375,241,733,214,475,1010]], E=[[63,191],[228,100],[377,376],[418,419],[519,518],[732,733],[833,961],[922,794]];
const pc=x=>{let t=0;for(;x;x&=x-1)t++;return t;};
const F=new Set(E.flat()),I=U.flat().filter(x=>!F.has(x)),all=Array.from({length:1024},(_,i)=>i);
const K=all.filter(x=>!U[0].includes(x)&&!U[1].includes(x)).map(x=>[x,pc(x)&1,I.reduce((m,y,i)=>m|(pc(x^y)<=2?1n<<BigInt(i):0n),0n),U[pc(x)&1].reduce((m,y,i)=>m|(pc(x^y)===2?1n<<BigInt(i):0n),0n)]);
const pop=x=>{let c=0;for(;x;x&=x-1n)c++;return c};

function search(e){
 let work=0, best=null;
 for(let bit=0;bit<2;bit++){
  const L=K.filter(([x,p,b])=>p===bit&&pop(b)<=e);
  function f(L,S,W,R){
   work++;
   if(R.length&&pop(W)<=R.length)return {S:S.toString(),W:W.toString(),R,bit};
   if(pop(W)>R.length+L.length)return;
   for(let i=0;i<L.length;i++){
    const [x,_,b,w]=L[i],T=S|b;
    if(pop(T)>e)continue;
    const z=f(L.slice(i+1).filter(([y,_,c])=>pc(x^y)>=4&&pop(T|c)<=e),T,W|w,[...R,x]);if(z)return z;
   }
  }
  const v=f(L,0n,0n,[]);if(v)return {v,work};
 }
 return {work,none:true};
}
const cert=search(6);
if(!cert.none||cert.work!==136123)throw Error('certificate');
```

This result concerns the finite ten-cube register and does not establish arithmetic gluing.
