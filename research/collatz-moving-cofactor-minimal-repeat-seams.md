# Moving factor inventories have two exact coprime seams

The [fixed-family obstruction](https://github.com/eliottcassidy2000/math/blob/4ea4ca678900df29fa4d8ab8f218633f78ae48a1/research/collatz-endpoint-pell-siegel-closes-ramified-covers.md) leaves moving integer factors open. A useful finite rule for searching them is that primes may transfer across two different repeat rows only through a *single signed determinant*. At the smallest determinants this rule becomes exact coprimality or a one-bit overlap, with no factoring required.

For the minus rail let N=v(2124v−895), with v=6144T+1. For the repeat phases y=4l and y'=4m write the physical products as P=lN+c and Q=mN+d. A common divisor must divide mc−ld. Also N is odd for every T, so the phase 7316 product (l=1829) is odd exactly when c is even. The [minimum-phase masks](https://github.com/eliottcassidy2000/math/blob/890d99c49b2c187a66091184d3e4d24d59639732/research/collatz-price-three-singleton-6016-endpoints-at-7708.md) permit 7316 paired with 7544 or 7708; use one centered read at each repeat and put the following offsets on the two extra reads.

* **7316 with 7544:** the smallest nonzero absolute determinant is 2, uniquely at (c,d)=(-353,-364). Here both products are even, so their gcd is exactly 2 at every T.
* **7316 with 7708:** the smallest absolute determinant is 1, at (c,d)=±(56,59). The two products are coprime at every T.

Relative to the endpoint H=4N−1, the same identity gives gcd(P,H)=gcd(l+4c,H), because H is odd. The 7544 minimum pair has endpoint resultants 417=3·139 and 430=2·5·43, and the 7708 **negative** pair has 1605=3·5·107 and 1691=19·89. In particular, on the existing T=2 seeded Pell orbit H=H₀U², the negative 7708 seam forces a factor 5 at 7316 while the 7708 product is not forced to share any prime with H₀. To make all statements exact including U, keep U=1 modulo the product of these finitely many odd primes by powering the Pell unit. Then the gcds are the gcds with H₀, namely 5 and 1. Thus this pair leaves the repeat phases coprime *and* gives a controlled transfer of one endpoint prime to a specified repeat without imposing a fixed algebraic factorization. It does not yet produce balanced factors at growing T.

```js
const a=[164,184,84,124,94,144,104,129,59,64],w=[1,2,1,1,2,1,1,2,2,1];
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r},g=(a,b)=>b?g(b,a%b):a;
function window(y,r,j){
 const d=a.map(x=>(x*j-4*r+6144)%6144);
 const I=a.flatMap((x,i)=>y%x?[]:[i]);
 return [Math.max(...I.map(i=>Math.ceil(-y/a[i]*d[i]/4))),
   Math.min(...I.map(i=>Math.ceil(y/a[i]*(48-d[i])/4)-1))];
}
function scan(cap,forced,count=1){
 let X=[];
 for(let y=1;y<=cap;y++){
  const J=a.flatMap((v,i)=>y%v?[]:[i]);
  if(J.reduce((s,i)=>s+w[i],0)!==3)continue;
  if(y%4)throw Error("bad price-three phase");
  const word=a.reduce((s,v,i)=>{const b=Math.floor(y/v)&1;
    return s|(b<<i)|((b^Number(y%v===0))<<(i+10));},0);
  X.push({y,J,word});
 }
 const by=a.map((_,i)=>X.flatMap((r,j)=>r.J.includes(i)?[j]:[])),use=[],N=a.map(()=>3);
 let good=0,minRepeat=15,best=null,all=[];
 function go(block){
  if(N.every(x=>!x)){
   if(use.filter(x=>x===t).length!==count)return;
   if(use.length!==14)throw Error("weight");
   const M=Array.from({length:20},(_,i)=>use.reduce((s,j,h)=>s|((X[j].word>>i&1)<<h),0));
   if(!M.every((x,i)=>M.slice(0,i).every(y=>pop(x^y)>=3)))return;
   good++; all.push(use.map(j=>X[j].y).sort((a,b)=>a-b)); const rr=14-new Set(use).size;if(rr<minRepeat){best=use.map(j=>X[j].y).sort((a,b)=>a-b);minRepeat=rr;}
   return;
  }
  let v=-1,J,b=Infinity;
  for(let i=0;i<10;i++)if(N[i]){
   const Q=by[i].filter(j=>!(block>>BigInt(j)&1n)&&X[j].J.every(k=>N[k]>0));
   const merit=Q.length**N[i];if(!merit)return;
   if(merit<b){b=merit;v=i;J=Q;}
  }
  const B=by[v].reduce((s,j)=>s|1n<<BigInt(j),block);
  function take(i,k){
   if(!k){go(B);return;}
   for(;i<J.length;i++){
    const j=J[i],I=X[j].J;if(!I.every(v=>N[v]>0))continue;
    I.forEach(v=>N[v]--);use.push(j);take(i,k-1);use.pop();I.forEach(v=>N[v]++);
   }
  }
  take(0,N[v]);
 }
 const t=X.findIndex(x=>x.y===forced); if(t<0)return null;for(let i=0;i<count;i++)use.push(t);X[t].J.forEach(i=>N[i]-=count);go(0n);return {best,good,minRepeat,all};
}



const {all:menus}=scan(7708,6016,1);
const count=(m,y)=>m.filter(x=>x===y).length;
for(const [y,M,R] of [[7544,2,[[-353,-364]]],[7708,1,[[-56,-59],[56,59]]]]){
 if(!menus.some(m=>[7316,y].every(x=>count(m,x)===2)&&14-new Set(m).size===2))throw Error('no matching menu');
 const l=1829,m=y/4,[a,b]=window(7316,1227,1229),[z,t]=window(y,1227,1229);
 let small=Infinity,S=[];
 for(let c=a;c<=b;c++)if(c)for(let d=z;d<=t;d++)if(d){
  const D=Math.abs(m*c-l*d);
  if(D<small){small=D;S=[]}
  if(D===small)S.push([c,d]);
 }
 if(small!==M||JSON.stringify(S)!==JSON.stringify(R))throw Error('bad minimum');
}
const v=12289n,H0=4n*v*(2124n*v-895n)-1n;
if(g(H0,1605n)!==5n||g(H0,1691n)!==1n)throw Error('endpoint seam');
```
