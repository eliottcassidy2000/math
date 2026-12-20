# Every independent coarse box has named upper bounds on raw heights

A [large Cartesian certificate](https://github.com/eliottcassidy2000/math/blob/f94be25933f1e4e97b59879d8b095c05d236269d/research/gilbreath-row110-product-bounds-181925-up-to-twelve.md) verifies many independently varying gaps. An opposite-direction test applies to **every** such product bank that contains the true tape and must give its exact row 110. It uses a one-ended receipt and requires neither a box-propagation heuristic nor a wheel.

Fix the true normalized gap tape G, and write R_t=D^t G. For changing only raw index j, the endpoint train on a cone of depth d with j as its leftmost input folds the new value against R_t(j+1), for t=0,…,d−1. The rightmost version folds against R_t(j−t−1). Neither toll cone sees the modified height. Let the two toll sums be L and R when the indicated cones exist. Since |z−c|≥z−c, any replacement x preserving this seed necessarily satisfies

    x ≤ min(L + R_d(j), R + R_d(j−d)),

omitting a term if its cone does not exist. Thus each upper endpoint of a Cartesian raw bank containing G has a universal named ceiling, even if its other intervals are arbitrarily wide.

Two nearly saturated sites on the 262,144-gap prefix:

| raw index (zero based) | consecutive primes | true half-gap | left cap | right cap |
|---:|---:|---:|---:|---:|
| 104069 | 1,357,201–1,357,333 | 66 | 100 | **66** |
| 224657 | 3,117,299–3,117,421 | 61 | **63** | 105 |

The first is the unique position whose endpoint ceiling is already attained by the true value; the second is the unique site with slack 2. In particular a proposed band containing both 66 and 68 cannot work there, even with exact values everywhere else. This does **not** force 66 to be read exactly: a lower alternative may survive, and the standard band for 66 is {64,66}. It also does not constrain banks where changing one gap forces a change elsewhere (such as linked position paths).

The finite census uses two streaming toll registers and ordinary difference rows, with no arbitrary interval choices or scan over proposed magnitudes. This is a necessary bound for the finite seed, not a claim of optimal independent-box acquisition.

```js
const N=262144,D=110,F=new Uint8Array(3700000),P=[];
for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){
 P.push(p);for(let j=p*p;j<F.length;j+=p)F[j]=1;
}
let row=Uint16Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2);
const raw=row.slice(),l=new Uint32Array(N),r=new Uint32Array(N);
for(let d=0;d<D;d++){
 for(let j=0;j<N-D;j++)l[j]+=row[j+1];
 for(let j=D;j<N;j++)r[j]+=row[j-d-1];
 for(let i=0;i<N-d-1;i++)row[i]=Math.abs(row[i]-row[i+1]);
}
let low=[];
for(let j=0;j<N;j++){
 const L=j<N-D?l[j]+row[j]:Infinity,R=j>=D?r[j]+row[j-D]:Infinity;
 const slack=Math.min(L,R)-raw[j];
 if(slack<0)throw Error(j);
 if(slack<=2)low.push([j,raw[j],L,R,P[j+1],P[j+2]]);
}
if(P.at(-1)!==3681151||String(low)!=="104069,66,100,66,1357201,1357333,224657,61,63,105,3117299,3117421")throw Error(low);
```
