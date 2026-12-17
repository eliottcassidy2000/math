# Prime 59 marks all four directional-minimum Mondrian Pell packets

The [29-adic address](https://github.com/eliottcassidy2000/math/commit/ed07c1ca919895a12f6ab2ed2ded7c8b4f394de5) works on the taller-than-wide minimum, but neither minimum wider-than-tall orbit has that mark. The next comparison gives a prime that reads both signs: **59 reaches the horizontal coordinate in all four minimum packets**, through the same period-29 digit relay. The four seeds are those in the [directional minimum reduction](https://github.com/eliottcassidy2000/math/commit/ade6b9b2f02650c09d583edcf351195e8e147832).

| Seed | Zero stage mod 29 | Zero stage mod 29·59 | Zero stage mod 29·59² | Zero stage mod 29·59³ |
|---|---:|---:|---:|---:|
| (87,136) | 7 | 1283 | 25237 | 4466993 |
| (−87,136) | 22 | 428 | 75712 | 1488998 |
| (7008,10955) | 11 | 446 | 87707 | 4327565 |
| (7008,−10955) | 18 | 1265 | 13242 | 1628426 |

Outside the named mod-29 stage, the horizontal coordinate is a 59-unit. In that stage class, put j=j₀+29t. There is one η∈Z₅₉ for each packet such that `v₅₉(x_j)=1+v₅₉(t−η)`. The vertical coordinate is a unit throughout the marked class. It follows either from the norm d being a unit at 59 or directly from the orbit. No two packets have the same stage class mod 29, so with a named starting seed the four discrete marks remain separate. This is not a statement that any one of these packets wins the full marked aspect frontier.

## Proof and replay

Let T be the exact integral Pell matrix. Modulo 59 the orbits have length 29, each with one horizontal zero (the finite display below verifies this). Modulo 59² the coefficients of ε²⁹ in the quadratic basis are 1 and 1180=59·20. Thus T²⁹≡I+59M and the first component of M applied to a marked point is 275·20 times its vertical coordinate mod 59, a unit. Successively raising T²⁹ to powers of 59 gives the same first derivative at each next digit. There is exactly one finer zero lift in each class. Its complements give the exact valuation law.

```js
const p=59n,R=202119548401n,S=470172621n,K=184800n;
function walk(x,y,j,M){
 let a=R%M,b=S%M;while(j){
  if(j&1n)[x,y]=[(a*x+275n*b*y)%M,(672n*b*x+a*y)%M];
  [a,b]=[(a*a+K*b*b)%M,2n*a*b%M];j>>=1n;
 }return [(x%M+M)%M,(y%M+M)%M];
}
if(walk(1n,0n,29n,p*p).join()!=="1,2773")throw Error("return coefficients");
const table=[[87n,136n],[-87n,136n],[7008n,10955n],[7008n,-10955n]].map(([x,y])=>{
 let hit=[];for(let j=0n;j<29n;j++)if(walk(x,y,j,p)[0]===0n)hit.push(j);
 if(hit.length!==1||walk(x,y,29n,p).join()!==walk(x,y,0n,p).join()||
  walk(x,y,hit[0],p)[1]===0n)throw Error("mod-59 clock");
 let j=hit[0],r=[String(j)];
 for(let k=1n;k<=3n;k++){
  const step=29n*p**(k-1n);hit=[];
  for(let a=0n;a<p;a++)if(walk(x,y,j+step*a,p**(k+1n))[0]===0n)hit.push(j+step*a);
  if(hit.length!==1)throw Error("lift");j=hit[0];r.push(String(j));
 }return r;
});
if(JSON.stringify(table)!=="[[\"7\",\"1283\",\"25237\",\"4466993\"],[\"22\",\"428\",\"75712\",\"1488998\"],[\"11\",\"446\",\"87707\",\"4327565\"],[\"18\",\"1265\",\"13242\",\"1628426\"]]")throw Error("table");
```
