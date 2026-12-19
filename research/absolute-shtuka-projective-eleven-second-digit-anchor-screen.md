# Second projective digits force incumbent anchors at 2510 ratios

This strengthens the [missing-anchor multiplicity screen](./absolute-shtuka-projective-eleven-missing-anchor-multiplicity-screen.md). At 2510 of the 2700 possible product ratios, a competitive eleven-column frame must contain one of the eight anchor types already in the incumbent. The smallest ratio not forced is 1920 (formerly 1280). This is a restriction on charts and does not exclude the ratios themselves.

## Two extra valuation flags

At least nine triangles have all three directions in one first-level 2-adic class, since the minimum of the sum of binomial occupancies choose three over three classes of 11 labels is attained by 4,4,3. Within each class there are only two second-level lifts. Thus the triangle has three even edges and at least one edge divisible by 4, so its product is divisible by 16. At least three triangles are in one first-level 3-adic class by the same balance argument for occupancies 3,3,3,2. Their products are divisible by 9 (in fact by 27).

For t≥11 the original pointwise bound can be upgraded to
```
t ≥ 11 (12/11)^[2|t] (15/12)^[5|t] (14/12)^[7|t] (4/3)^[16|t] (3/2)^[9|t].
```
The replay checks each flag subset by testing the smallest multiple of the lcm of its required divisors that is at least 11. The exception ratios at t=7,8,9,10 are now 6/11,2/3,6/11,2/3. Use the same count bounds as before: at most 3+v₇(k),v₂(k),v₃(k),5+v₅(k), respectively, where the full product is Bk. Multiply the pointwise bound over all triangles, using the compulsory counts 117,45,27,9,3 and dividing by the relevant exception factors. The replay gives the stated exact screen, including forcing an incumbent anchor at k=2699. At the incumbent itself there is no improved claim about the missing charts.

```js
const flags=[[2,12,11],[5,15,12],[7,14,12],[16,4,3],[9,3,2]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let m=0;m<32;m++){
 let n=11,d=1,q=1;
 for(let i=0;i<5;i++)if(m>>i&1){const [p,a,b]=flags[i];n*=a;d*=b;q=q*p/gcd(q,p);}
 if(Math.ceil(11/q)*q*d<n)throw m;
}
const B=66367674777600000n,L=11n**48n*12n**45n*15n**45n*14n**27n;
const val=(k,p)=>{let a=0;while(k%p===0){k/=p;a++;}return BigInt(a);};
const forced=[],remain=[];
for(let k=1;k<=2700;k++){
 const ac=3n+val(k,7)+val(k,3), b=5n+val(k,2)+val(k,5);
 if(L*4n**9n*3n**3n*6n**ac*2n**b>(B*BigInt(k))**9n*3n**9n*2n**3n*11n**ac*3n**b)forced.push(k);
 else remain.push(k);
}
if(forced.length!==2510||remain[0]!==1920||forced.at(-1)!==2699)throw [forced.length,remain[0],forced.at(-1)];
```
