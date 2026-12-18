# The period-three gate cools by M, with one extremizer up to reflection

This proves the all-cap upper bound left open by [Littlewood's witness](https://github.com/eliottcassidy2000/math/blob/c4bc2354f7a081d800ecb5b4213584488c1b908b/research/littlewood-gilbreath-period-three-integer-cooling-witness.md): at every integer cap M≥2 the longest time to the binary lane is M double steps. For M≥6 the only maximizers, in Littlewood's coordinate order, are (0,M,1) and its reflection (M,0,1).

Use a cyclic relabeling so that Littlewood's map is T(a,b,c)=(|b−c|, f(c,a), f(a,b)), with f(x,y)=||x−1|−|y−1||. It commutes with interchanging b,c. Let h=max(a,b,c), and consider only h≥2. The last two outputs are at most h−1, so height can stall only when {b,c}={0,h}. The known witness becomes (1,0,h) up to reflection.

Here is a ceiling induction, with the small base obtained from the exact replay below (h≤7). Assume h≥8.

* If the first step drops by at least two, the induction bound gives time at most h−1. If it drops by just one, attaining time h would require T(a,b,c)=(1,0,h−1) up to reflection. For this output, f(a,b)=h−1 forces {a,b}={1,h} and f(c,a)=0 forces c=a. That makes |b−c|=h−1 rather than 1. So a first-step drop never attains h.
* On a stall, take (b,c)=(0,h). If a=1 this is Littlewood's witness. Otherwise the first output is (h,u,v), with u,v≥0 and u+v=h−2: for a=0 the pair is (h−2,0), and for a≥2 it is (h−a,a−2). In the next output, both last coordinates are positive because u,v≤h−2. If neither u nor v is 1, its height is at most h−2. It cannot attain equality in the total time h: a second-step height less than h−2 is already enough, and at exactly h−2 neither tail coordinate is zero, excluding the induction's maximizing pair.
* If u or v is 1, the second output is (h−4,h−1,3) up to reflection. The third has height max(h−4,3,|h−7|)=h−4, enough for strict inequality as well.

Thus the only plateau that spends the full budget is the marked witness. The argument controls actual integer dynamics of a three-periodic lane, not cap-box certificates on wider clocks or a prime wall.

```js
const f=(a,b)=>Math.abs(Math.abs(a-1)-Math.abs(b-1));
const T=([a,b,c])=>[Math.abs(b-c),f(c,a),f(a,b)];
const maximum=a=>Math.max(...a);
const counts=[];
for(let M=2;M<=7;M++){
 let equality=0;
 for(let a=0;a<=M;a++)for(let b=0;b<=M;b++)for(let c=b;c<=M;c++){
  if(maximum([a,b,c])!==M)continue;
  let x=[a,b,c], t=0;
  while(maximum(x)>1 && t<M){x=T(x);t++;}
  if(maximum(x)>1)throw Error('base upper bound');
  if(t===M){equality++;if(M>=6 && !(a===1&&b===0&&c===M))throw Error('base uniqueness');}
 }
 counts.push(equality);
}
if(String(counts)!=='3,6,3,3,1,1')throw Error('base census');
```
