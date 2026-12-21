# Translated-ball lower bound at triangular depth eleven

The depth-eleven nonhalting triangular clock has an unrestricted finite-model bracket **[542,1008]**. The upper end is the [genuine quotient of order 1008](https://github.com/eliottcassidy2000/math/blob/075a8b1510174c134c26fa3bf6155b167b6b8417/research/euler-triangular-depth-eleven-exact-genuine-quotient-minimum.md). The lower end improves the radius-five packing of 378 without assuming commutation or an actual quotient. The [separately resolved order-five branch](https://github.com/eliottcassidy2000/math/blob/394670f9ec548829504d24dfb3cb5383045c3e40/research/hadamard-triangular-halted-depth-eleven-forces-quotient.md) is already exact at 1110; the same general packing argument gives 530 there.

Take the source's radius-five ball B and its left translate bB. Choose one word of length at most five per B element, and for the elements of bB outside B write b times such a word. Inside B, different points remain distinct by a comparison of length at most ten. Inside bB, cancel the initial b and again compare through length ten. Across B and bB the comparison uses at most eleven letters. Thus the disjoint selected representatives inject into any depth-eleven model. The source's exact count is 378+164=542.

Do not also add Bb without a new argument: the cross comparisons between bB and Bb could require twelve letters, and rewriting in the source group alone is not justified in a model that might fail one of the twelve-letter relations.

```js
function calc(p){
const mod=d=>p?(d%p+p)%p:d,key=x=>x.join(),id=[0,0,0,0],a=[1,1,0,0],b=[0,0,0,1];
function M([d,u,v,j],[e,x,y,k]){for(let i=0;i<j%3;i++)[x,y]=[-y,x-y];return [mod(d+(j&1?-e:e)),u+x,v+y,(j+k)%6];}
const gs=[a,[mod(-1),-1,0,0],b,[0,0,0,5]];
const D=new Map();let words=[[id,[]]];D.set(key(id),[[]]);
for(let l=1;l<=6;l++){const W=[];for(const [t,w] of words)for(let i=0;i<4;i++){if(w.length&&w.at(-1)===(i^1))continue;const s=M(t,gs[i]),v=[...w,i],k=key(s);W.push([s,v]);if(!D.has(k))D.set(k,[]);D.get(k).push(v);}words=W;}
const B=new Set([...D].filter(([,v])=>v[0].length<=5).map(([k])=>k));
const Bv=[...B].map(k=>k.split(",").map(Number));
const U=new Set(Bv.map(x=>key(M(b,x))).filter(k=>!B.has(k)));
const V=new Set(Bv.map(x=>key(M(x,b))).filter(k=>!B.has(k)&&!U.has(k)));
return [B.size,U.size,B.size+U.size];}
if(String([calc(0),calc(5)])!=="378,164,542,378,152,530")throw Error("census");
```
