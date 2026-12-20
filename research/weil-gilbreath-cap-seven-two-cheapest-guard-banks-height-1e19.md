# Two cap-seven adjacency guard families are excluded through 10^19

For the actual cap-seven nine-run shape 765154515673, compare the [96 cutoff-37 guard classes](https://github.com/eliottcassidy2000/math/blob/fe832e901e46fc03ecc4e1abc77b1a5cd558006a/research/erdos-gilbreath-cap-seven-adjacency-guard-exact-37.md) with the [minimum-modulus guard bank](https://github.com/eliottcassidy2000/math/blob/2b0304315096325766ec2a9d51d7e08b52e53fd5/research/gauss-gilbreath-cap-seven-minimum-guard-modulus.md). Both families, in both orientations, have **no selected-prime occurrence at prime starts at most 10^19**. The cheaper classes are sufficient conditions for adjacency, not necessary ones. In particular the known actual hit is not under examination here.

The minimum-modulus bank omits 7 and 23 and adds 41. I independently recover [Littlewood's two classes](https://github.com/eliottcassidy2000/math/blob/009599c3288c0b98bfa8a8be2143aca790498171/research/littlewood-gilbreath-cap-seven-guard-count-and-size-frontier.md), starts 1003093216403 and 1288301476223 modulo 1889753189610. Despite the smaller modulus **per class**, the union of the cutoff-37 classes is **1968/161 times as dense**: 96 classes versus two, with modulus ratio 161/41.

| Guard bank | Orientation | Starts checked | Survived sieve through 5000 | Final survivors |
|:---|:---|---:|---:|---:|
| Cutoff 37 | Forward | 129,367,182 | 1,990 | 0 |
| Cutoff 37 | Reverse | 129,367,180 | 1,965 | 0 |
| Minimum modulus | Forward | 10,583,392 | 34 | 0 |
| Minimum modulus | Reverse | 10,583,393 | 35 | 0 |

For any class a mod M, a marked offset h is zero modulo an additional prime p precisely at lift indices k≡−(a+h)M⁻¹ mod p. Every least representative is greater than 5000, so those divisors are proper. Every remaining start has a marked integer v with **2^(v−1) ≠ 1 mod v**, a certificate of compositeness by Fermat's little theorem. No successful Fermat test was accepted as a proof of primality. Reflection sends the entire class a to −a−110 mod M, not to itself. The finite forward/reverse counts need not agree.

In the cutoff-37 bank, the [3-change components of 9 and 87 classes](https://github.com/eliottcassidy2000/math/blob/fcc1e08dc5f576702700743c2564fcac08451d82/research/erdos-gilbreath-cap-seven-guard-reconfiguration.md) contribute (190,1800) forward and (167,1798) reverse survivors of the small-prime sieve. The class-scale distribution is not intrinsic in the limit: for any fixed extra finite wheel, full periods of its product in k have identical surviving fractions in every class, since at each p the map k↦a+Mk is bijective. Deviations in the table are finite interval effects; this statement is not a prime density claim.

The [parental phase lock](https://github.com/eliottcassidy2000/math/blob/6bd0b3ccb6bb86952bc1165cf1b2b27e0ac95b2d/research/fermat-gilbreath-cap-eleven-adjacency-guard-parent-lock.js) motivates checking components separately; the [fixed-path staircase](https://github.com/eliottcassidy2000/math/blob/c81ebafa90713acb2c8c7dca53184c89490f6f94/07-reflections/two-models-staircase-recursion.md) suggests retaining the named lift; [grid lock](https://github.com/eliottcassidy2000/math/blob/9c1a9d5c2d556bcd8bda5ed34f0da5d6f512d93f/research/gilbreath-marked-starts-universal-grid-lock.md) separates period counts from clipped start intervals. The first row and its reflection independently extend [Cauchy's 10^18 check](https://github.com/eliottcassidy2000/math/blob/4c072e6c33df945624d672707d08a7dde00a24a5/research/cauchy-gilbreath-cap-seven-cheapest-guards-height-1e18.md).

## Replay

```js
const Z=[0,14,26,36,38,48,56,66,68,78,90,104,110],A=[3,5,7,11,13,17,19,23,29,31,37],B=[3,5,11,13,17,19,29,31,37,41];
function phases(Z,B){
 const H=Array.from({length:Z.at(-1)/2-1},(_,i)=>2*i+2).filter(a=>!Z.includes(a));
 const options=B.map(p=>Array.from({length:p},(_,a)=>a).filter(a=>Z.every(x=>(a+x)%p)));
 const R=H.filter(h=>options.every((A,j)=>A.length!==1||(h+A[0])%B[j]));
 const U=(1<<R.length)-1;
 const W=options.map((A,j)=>A.map(a=>[a,R.reduce((s,h,k)=>s|(!((h+a)%B[j])?1<<k:0),0)]));
 const suffix=Array(B.length+1).fill(0);for(let j=B.length-1;j>=0;j--)suffix[j]=W[j].reduce((s,x)=>s|x[1],suffix[j+1]);const miss=new Set(),E=[];
 function visit(j,s,n,M){
   if(j===B.length){if(s!==U)return false;E.push(n);return true;}
   if((s|suffix[j])!==U)return false;
   const key=j*2**R.length+s;if(miss.has(key))return false;
   let found=false;const p=B[j];for(const [r,m] of W[j]){let x=n;while(x%p!==r)x+=M;if(visit(j+1,s|m,x,M*p))found=true;}
   if(!found)miss.add(key);return found;
 }
 visit(0,0,1,2);return E.sort((a,b)=>a-b);
}
function scan(Z,E,X,mod,Pmax=5000){
 const M=mod, MM=Number(M), P=[];for(let p=3;p<=Pmax;p++){let ok=true;for(let d=2;d*d<=p;d++)if(p%d===0){ok=false;break;}if(ok&&MM%p)P.push(p);}
 function inv(a,p){let x=1,y=0,b=p;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}if(a!==1)throw Error("nonunit");return (x%p+p)%p;}
 function pow(b,e,n){let x=1n;while(e){if(e&1n)x=x*b%n;b=b*b%n;e>>=1n;}return x;}
 const sums=[];for(let rev of [false,true]){
 const m=Z.at(-1), T=rev?Z.map(x=>m-x).reverse():Z,S=rev?E.map(x=>(MM-(x+m)%MM)%MM).sort((a,b)=>a-b):E;
 const wheel=P.map(p=>[p,inv(MM%p,p),[...new Set(T.map(a=>a%p))]]);
 const Q={rev,total:0,finite:0,fermat:0,unknown:[],maxP:0,maxF:0,example:null,byPhase:[]};
 for(const a of S){
  if(BigInt(a)>X)continue;
  const K=1+Number((X-BigInt(a))/M),live=new Uint16Array(K);
  for(let i=0;i<wheel.length;i++){
   const [p,s,R]=wheel[i];const phase=a%p;
   for(const o of R){let k=((p-(phase+o)%p)*s)%p;for(;k<K;k+=p)if(!live[k])live[k]=i+1;}
  }
  let ct=0;for(let k=0;k<K;k++){const j=live[k];Q.total++;if(j){Q.finite++;Q.maxP=Math.max(Q.maxP,P[j-1]);continue;}
   ct++;const n=BigInt(a)+BigInt(k)*M;let witness;
   for(let b of [2n,3n,5n,7n,11n,13n,17n]){for(let o of T){let v=n+BigInt(o);if(v>b&&pow(b,v-1n,v)!==1n){witness=[String(n),o,Number(b),String(pow(b,v-1n,v))];break;}}if(witness)break;}
   if(witness){Q.fermat++;if(!Q.example)Q.example=witness;Q.maxF=Math.max(Q.maxF,witness[2]);}else Q.unknown.push(String(n));
  }
  Q.byPhase.push([a,K,ct]);
 }
 sums.push(Q);
 }
 return sums;
}
function split(Z,E,rows){
 const M=7420738134810,H=[3,5,7,11,13,17,19,23,29,31,37];
 const todo=new Set(E),D=[];while(todo.size){const a=[...todo][0],L=[a];todo.delete(a);for(let x of L)for(let y of [...todo])if(H.filter(p=>x%p!==y%p).length<=3){todo.delete(y);L.push(y);}D.push(L);}
 return D.sort((a,b)=>a.length-b.length).map(L=>{const V=new Set(L.map(x=>(M-(x+Z.at(-1))%M)%M));return [L.length,...rows.map((r,k)=>r.byPhase.filter(a=>k?V.has(a[0]):L.includes(a[0])).reduce((s,x)=>[s[0]+x[1],s[1]+x[2]],[0,0]))];});
}
const E=phases(Z,A),F=phases(Z,B),X=10n**19n;
if(E.length!==96||JSON.stringify(F)!==JSON.stringify([1003093216403,1288301476223]))throw Error("phase count");
const R=[scan(Z,E,X,7420738134810n),scan(Z,F,X,1889753189610n)];
const T=R.map(S=>S.map(r=>[r.total,r.fermat,r.unknown.length,r.maxP,r.maxF]));
if(JSON.stringify(T)!==JSON.stringify([[[129367182,1990,0,4999,2],[129367180,1965,0,4999,2]],[[10583392,34,0,4943,2],[10583393,35,0,4751,2]]]))throw Error("height results");
if(JSON.stringify(split(Z,E,R[0]))!==JSON.stringify([[9,[12128175,190],[12128173,167]],[87,[117239007,1800],[117239007,1798]]]))throw Error("component results");
console.log(T,split(Z,E,R[0]));
```
