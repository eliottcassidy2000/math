# A smaller square rival at the earliest possible no-111 square chord

At the [earliest possible pre-drop chord](https://github.com/eliottcassidy2000/math/blob/8e08c110880f1388633c14b15c1659ecdbbdae7b/research/collatz-first-pre-drop-raw-square-exact-shortcut-four.md) with no 111, the prefix is 1101, the seed n=(16q²−23)/43, and the landing y=(27q²+23)/43. The chord root satisfies q≡±17 mod 43, q>0. **There is no fresh smaller square rival through 12 inverse moves on any lift. At 13 there are infinitely many**, using the reverse word EEOOOOEOOOOEO from y, where E(z)=2z and O(z)=(2z−1)/3. The actual incoming edge is odd, so the first inverse E gives a different edge.

## Complete short exclusion

Write the source after L inverses as (Aq²+B)/(43·3^h), with h the number of odd inverses. Initially A=27,B=23. An E doubles both; an O doubles A and replaces B by 2B−43·3^h. Every integral path must pass the congruence Aq²+B≡0 mod 3^h. For h≤3 test B≡0; for h>3 first require 27|B, then test the valuation and unit of −(B/27)/(A/27) modulo 3^(h−3). The residue at 43 is guaranteed by q≡±17. Parts of the tree need not be realizable since this is an exclusion sieve.

All q≥17. The height test is the linear inequality (A−16·3^h)q²+B+23·3^h<0. If its slope is nonnegative and it fails at q=17, the word fails on the entire class. For L≥3 the square test modulo 8 uses just B times the inverse of 43·3^h. At L=1,2 no smaller arm is possible: the first E gives 2y and it forces another E since 2y≡1 mod 3.

Exactly three words pass these filters through 12. A square source requires a norm equation with the listed additional divisibilities:

| L | Reverse word | X²−D Y²=N | Divisibilities |
|---|---|---|---|
| 10 | EEOOOOOOEO | D=43, N=4525 | 32 divides X, 9 divides Y |
| 11 | EEOOOOOOOEO | D=258, N=29710 | 64 divides X, 9 divides Y |
| 12 | EEOOOOOOOOEO | D=43, N=47125 | 64 divides X, 27 divides Y |

Use the units 3482+531√43 and 257+16√258 (norm one). For positive norm N reduce α=X+Y√D into [√(N/ε),√(Nε)) by powers of ε; if needed first negate both coordinates to get α>0. With ε=a+b√D this gives |Y|<√(2aN)/(2√D). Search |Y|≤429,122,1382 respectively; no orbit below these bounds has the required residues. For L=10 the only points in the larger interval are (2165,±330), and modulo 288 neither orbit hits the required pair of divisibilities. At 11 and 12 the bounded intervals contain no points. This proof uses only a positive norm-one unit, not its fundamentality.

## Surviving Pell rail

At length 13 the named tape yields
```
source = (221184q²−1357047)/(43·3⁹).
```
This is v² precisely when (X,Y)=(128q,27v) solves X²−86Y²=100522. Start from 404−27√86 and multiply by (10405+1122√86)^(225+288j), j≥0. Modulo 3456 the unit orbit has period 288, and at exponent 225 the state is (512,2241). Thus 128|X and 27|Y. The norm mod 43 gives q²≡31 and hence q≡±17. Source integrality also verifies every intermediate inverse: an intermediate value obtained in reverse from integer y has only a power of 3 as denominator, and obtained forward along the same affine word from integer v² it has only a power of 2 as denominator. The intersection is the integers, and the corresponding parity branches then follow. In the displayed source expression the height test against n is strict for q≥17. Both roots grow on the positive ray, producing infinitely many distinct seeds.

## Minimal replay

```js
const mod=(x,m)=>(x%m+m)%m;
function square3(x,e){
  let j=0;
  while(j<e&&x%3n===0n){x/=3n;j++;}
  return j===e || (j%2===0 && mod(x,3n)===1n);
}
let Q=[[54n,46n,1n,0,"E"]], hits=[];
for(let L=1;L<=12;L++){
  let R=[];
  for(let [A,B,P,h,s] of Q){
    let d=A-16n*P;
    if(L>=3&&(d<0n||d*289n+B+23n*P<0n)&&
        [0n,1n,4n].includes(mod(B*43n*P,8n)))hits.push([L,s]);
    R.push([2n*A,2n*B,P,h,s+"E"]);
    let b=2n*B-43n*P,p=3n*P,e=h+1;
    if(e<=3?b%p===0n:b%27n===0n&&square3((-b/27n)*(2n*A/27n),e-3))
       R.push([2n*A,b,p,e,s+"O"]);
  }
  Q=R;
}
if(JSON.stringify(hits)!==JSON.stringify([[10,"EEOOOOOOEO"],[11,"EEOOOOOOOEO"],[12,"EEOOOOOOOOEO"]]))
   throw Error("reverse candidates");
function isqrt(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
  for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function ray(D,a,b,M,x,y,f){
  let X=mod(x,M),Y=mod(y,M),p=X,q=Y,i=0;
  do{f(i,p,q);[p,q]=[mod(a*p+D*b*q,M),mod(b*p+a*q,M)];i++;}
  while(X!==p||Y!==q);
  return i;
}
for(let [D,N,a,b,s,t] of [
  [43n,4525n,3482n,531n,32n,9n],
  [258n,29710n,257n,16n,64n,9n],
  [43n,47125n,3482n,531n,64n,27n]]){
  if(a*a-D*b*b!==1n)throw Error("unit");
  let H=isqrt(N*2n*a/(4n*D))+1n;
  for(let y=-H;y<=H;y++){let u=D*y*y+N,x=isqrt(u);
    if(x*x!==u)continue;
    ray(D,a,b,s*t,x,y,(_,p,q)=>{
      if(p%s===0n&&q%t===0n)throw Error("unexpected short square");
    });
  }
}
let h=[];
if(404n**2n-86n*27n**2n!==100522n||10405n**2n-86n*1122n**2n!==1n)throw Error("norm");
let T=ray(86n,10405n,1122n,3456n,404n,-27n,(i,p,q)=>{
  if(p%128n===0n&&q%27n===0n)h.push(i);
});
if(T!==288||h.join()!=="225")throw Error("constructive square");
```

The theorem is specific to the first possible no-111 chord landing. It does not rule out shorter square rivals at other landings or establish general Collatz descent.
