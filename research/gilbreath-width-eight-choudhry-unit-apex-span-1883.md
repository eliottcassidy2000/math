# Width eight: Choudhry’s nonsymmetric quintets give a unit collision at span 1883

The [reflection veto](https://github.com/eliottcassidy2000/math/blob/38462f91199df0a9d600a98be128c4cdd076cb8e/research/riemann-gilbreath-symmetry-veto-width-eight-nine.md) forces a genuinely nonsymmetric five-root seed. The [squared-Letac construction](https://github.com/eliottcassidy2000/math/blob/065e98b519bbd46093503523dc60cffa429329ee/research/littlewood-gilbreath-width-eight-four-moment-unit-apex.md) independently settles existence. This note shrinks the explicit witness and uses a different, degree-four Prouhet–Tarry–Escott family.

In [Ajai Choudhry’s 2003 paper, equation (2.15)](https://www.e-periodica.ch/cntmng?pid=ens-001%3A2003%3A49%3A%3A77#page=4), specialize its rational parameter to 1/15. Clear denominators, divide by the common scale factor of the differences, and translate the smallest entry to zero. The free offset alternatives are

```
(16,21,266,565,600) versus (0,40,261,581,586).
```

Translate them both by 1135 and use the four common pins 0,362,1819,1883:
```
0 362 1151 1156 1401 1700 1735 1819 1883
0 362 1135 1175 1396 1716 1721 1819 1883
```
The free power sums through degree four are (7143,10524163,15955274943,24807033910723); the degree-five sums are different. The full strict tape and apices are
```
+-++-+- / +--+-- / +-++- / +--+ / +-+ / +- / +
1 and 67.
```
The first five moments recover the quintet by Newton identities; this pair proves four do not, even if one apex is one.

For any positive M, multiply the offsets by M except for the shared endpoint, which becomes 1882M+1. All the nonfinal comparisons remain strict in the normalized interval (1882,1883], because their endpoint dependence is affine within the common tape and each sign is the same at both ends. The final comparisons there are S−1882 and 66+S−1882, so the rescaled apices are 1 and 66M+1. With M=3 the half-span is only 5647 and the **union** of the two doubled offset lists passes every prime wheel: direct checks at 2,3,5,7,11,13,17 suffice (there are at most 18 marks). To match any prescribed finite odd wheel as well, take M divisible by that wheel and all odd primes through 17. Even at a common origin this gives just two classes for each guarded odd prime. This is admissibility only, not a simultaneous consecutive-prime realization.

```js
const A=[0,362,1151,1156,1401,1700,1735,1819,1883];
const B=[0,362,1135,1175,1396,1716,1721,1819,1883];
function calc(x){
 let u=x.slice(1).map((q,i)=>q-x[i]),rows=[];
 while(u.length>1){
  const d=u.slice(1).map((q,i)=>q-u[i]);
  rows.push(d.map(q=>q<0?"-":q>0?"+":"0").join(""));
  u=d.map(Math.abs);
 }
 return [rows.join(" "),u[0]];
}
const ms=(x,k)=>x.slice(2,7).reduce((s,y)=>s+BigInt(y)**BigInt(k),0n);
for(let k=1;k<=5;k++)if((ms(A,k)===ms(B,k))!==(k<=4))throw Error("moments");
const stretch=(x,m)=>x.map((y,i)=>i===8?1882*m+1:y*m);
for(const m of [1,3,105,15015]){
 const x=stretch(A,m),y=stretch(B,m),[g,a]=calc(x),[h,b]=calc(y);
 if(g.includes("0")||g!==h||a!==1||b!==66*m+1)throw Error("tape");
}
const a=stretch(A,3),b=stretch(B,3);
for(const p of [2,3,5,7,11,13,17])
 if(new Set([...a,...b].map(y=>2*y%p)).size===p)throw Error("wheel");
```
