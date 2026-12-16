# A fixed binary checksum suffices for the whole 6/12 wheel

The [ternary moment and raw-probe theorem](https://github.com/eliottcassidy2000/math/blob/8cfa3e7d241e24f241c2f49f64181907e62e2031/research/gilbreath-six-twelve-wheel-ternary-checksum-and-sharp-probes.md) shows that the parity of its natural weighted moment fails. Nevertheless a single **fixed binary linear** checksum works for the entire wheel. After length, the wall trace, and the total number of 12s are given, read the XOR of the three 12-indicators at positions **3,4,10**. This is the unique minimum-support fixed binary linear checksum in the unmarked model. If the first gap is fixed to 6, XOR positions **5,10** instead, again the unique minimum-support check. Indices are one-based after the initial gap 4; omitted positions have value zero.

For a two-word report fiber with difference mask D, an XOR checksum on mask K works precisely when parity(K & D)=1. This is stronger than requiring that K hit the support: an even hit does not separate. The finite wheel census gives 29 constraints in the unmarked case and 21 in the marked case. Their affine solution sets have respectively 32 and 128 masks on 13 nominal positions. The supporting positions above are unique sparsest solutions. For lower bounds on support, the disjoint difference supports in the linked result already force 3 and 2 respectively. Thus one fixed aggregate bit is enough, even though reading the contributing gaps as separate raw probes costs more. This only applies in the stipulated wheel/trace model, not to arbitrary top alphabets.

```js
function profiles(){const P=[5,7,11,13],F=new Map();function go(x,M,n,w,z,h,C,t){
 if(n){let key=[n,t,C].join(),A=F.get(key)??[];A.push([w,h]);F.set(key,A);}
 if(n===13)return;
 for(const g of [0,1]){const y=x+6+6*g,B=M.map((m,i)=>m|(1<<(y%P[i])));if(B.some((b,i)=>b===(1<<P[i])-1))continue;
 const u=w|(g<<n);let s=0;for(let j=n+1;j;j=(j-1)&(n+1))s^=(u>>(j-1))&1;
 const a=s*(1-z);go(y,B,n+1,u,a,h+g*(n+1),C+g,t+a);}
}go(4,P.map(q=>1|(1<<(4%q))),0,0,0,0,0,"");return [...F.values()].filter(x=>x.length>1);}

const pop=x=>x?1+pop(x&(x-1)):0;
for(const mark of [false,true]){
 const P=profiles().filter(v=>!mark||v.every(([w])=>!(w&1)));
 const B=Array.from({length:8192},(_,k)=>k).filter(k=>P.every(([[x],[y]])=>pop(k&(x^y))%2));
 const h=Math.min(...B.map(pop)),leaders=B.filter(x=>pop(x)===h);
 if(mark ? B.length!==128||leaders.join()!=='528'||h!==2 :
            B.length!==32||leaders.join()!=='524'||h!==3)throw Error([mark,B.length,leaders,h]);
}
```
