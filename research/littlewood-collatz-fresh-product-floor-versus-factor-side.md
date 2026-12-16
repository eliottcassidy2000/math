# Product floors force strictly larger fresh coordinate caps

Use the original fourteen reads at T=1373 on the minus board. Only the **fresh** reads are being charged. Compare a nine-fresh-read repair (23 total) with a ten-fresh-read repair that must contain a fresh XOR triangle (24 total). The [23-read product floor](https://github.com/eliottcassidy2000/abstract-structures/blob/54af17121325ae73a418bf4a644f04576e32226e/abstract-concepts/collatz-nine-displaced-repair-exact-physical-product-floor.md) and the [24-read product floor](https://github.com/eliottcassidy2000/abstract-structures/blob/5f533e2c972755bf8030931510b8eab5af103217/abstract-concepts/collatz-free-xor-reserve-exact-physical-product-cap.md) are known. The exact least maximal fresh coordinate **subject to keeping that product floor** is:

| Total reads | Sharp max fresh product | Exact side at that product |
|---:|---:|---:|
| 23 | 287593994427270674130 | 17394824655 |
| 24 with fresh reserve | 285062290626636442777 | 17258834099 |

However, raising the product ceilings by just **189** and **176**, respectively, allows a smaller fresh-coordinate cap **17023242609 on both banks**. Thus largest-product and fresh-coordinate optimization are strictly incompatible on both boards. The last side is a witness, **not** claimed globally minimal when product is unrestricted.

## Why the floors give side lower bounds

An optimal bank at integer product ceiling P must contain product P itself: otherwise it would fit under P−1. For each binding P, the replay certifies a complete factorization by trial division of its listed prime factors, enumerates every divisor d≤√P, and picks the largest one. The minimal possible larger coordinate is then P/d. Factoring one product proves the lower bound for **every** bank keeping that product ceiling, not just for a previously used set of quotient words.

For the upper bounds, retain the witness quotient words and get more balanced coordinates. In the repeated word at product interval [282946239688792906044, 282946239688792906667], two useful distinct replacements are 16804394288×16837633945 and 16792641556×16849418166. Both fit below either forced side. The 23-read bank needs just the first, and the 24-read bank uses both. For the relaxed product ceilings, replace the binding 23-read product by 16947949579×16969250061, and replace the binding 24-read product by 16745475417×17023242609 (the latter word is also present in the 23-read design and is rebalanced there). The following exact replay checks ownership, side, product cap, all 190 distances, and the fresh parity triangle.

This does not shrink or re-factor the fourteen inherited physical cells, and does not assert Collatz convergence.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n];
const v=6144n*1373n+1n,U=2124n*v-895n,N=v*U,mod=(x,p)=>(x%p+p)%p;
const M=a.map(c=>(c*N-mod(c*1229n-4n*1227n,6144n))/4n);M.push(...M.map(x=>x+12n));
const bits=P=>M.reduce((s,m,i)=>s|(Number(P/m&1n)<<i),0);
const base=[[3612,0],[4032,0],[5704,0],[6016,-376],[6136,0],[6192,-387],[7176,0],[7224,0],[7316,0],[7316,-165],[7488,0],[7544,0],[7708,0],[7708,25]].map(([y,d])=>BigInt(y)*N/4n+BigInt(d));
const A=[["16533308046","17394824655"],["10424440310","13092816634"],["14310419894","14644197560"],["11572287599","15960631465"],["12124684534","15844304676"],["16516891523","17258834099"],["13758627063","15665436797"],["16804394288","16837633945"],["11422870494","13337774214"]],B=[["9046706272","11386059592"],["14310419894","14644197560"],["5331764887","8362749884"],["10424440310","13092816634"],["10448588079","13062557779"],["12124684534","15844304676"],["16516891523","17258834099"],["13758627063","15665436797"],["16804394288","16837633945"],["16792641556","16849418166"]], F=[["2","3","2755551341","3","3","3","5","13","9911581"],["11","67","179","125201","13","1327602623"]];
function prime(p){if(p<2n)return false;for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return true;}
function minSide(P,L){if(!L.every(prime)||L.reduce((a,b)=>a*b,1n)!==P)throw Error("bad factorization");
 const D=[1n];for(const p of L)D.push(...D.map(q=>q*p));
 return P/D.reduce((a,b)=>b*b<=P&&b>a?b:a,1n);
}
function check(bank,cap,R,triangle){
 const rows=bank.map(z=>z.map(BigInt)), add=rows.map(([x,y])=>{if(x<1n||y<1n||x>R||y>R)throw Error("coordinates");return x*y;});
 const all=base.concat(add);
 if(all.length!==(triangle?24:23)||new Set(all).size!==all.length||add.reduce((a,b)=>a>b?a:b)!==cap||rows.flat().reduce((a,b)=>a>b?a:b)!==R)throw Error("stock");
 if(triangle){const [x,y,z]=add.map(bits);if((x^y)!==z||!(x&y)||!(x&~y)||!(~x&y)||!((~x&~y)&1048575))throw Error("triangle");}
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(all.filter(p=>(p/M[i]^p/M[j])&1n).length<5)throw Error("distance");
}
const p23=287593994427270674130n,p24=285062290626636442777n;
const r23=17394824655n,r24=17258834099n;
if(minSide(p23,F[0].map(BigInt))!==r23||minSide(p24,F[1].map(BigInt))!==r24)throw Error("divisor lower bound");
check(A,p23,r23,false);check(B,p24,r24,true);
A[0]=["16947949579","16969250061"];A[5]=["16745475417","17023242609"];B[6]=A[5];
check(A,p23+189n,17023242609n,false);check(B,p24+176n,17023242609n,true);
```
