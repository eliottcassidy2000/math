# Four elliptic anchors are necessary over F_(43²), even with root-dependent wiring

[Euler's odd-extension theorem](https://github.com/eliottcassidy2000/math/blob/c9bac348df7d6ebf839656f8a56196f15de272d1/research/euler-elliptic-three-anchor-odd-extension-degrees.md) leaves a formal collision at even degree, with two other anchor positions available to try. Over F_(43²) all three positions collide on **actual smooth curves**, not merely on Hasse-admissible integers. More strongly, **every** root-dependent three-anchor wiring in the regular-shore, color-local template fails at this field size. [Shannon's four-anchor construction](https://github.com/eliottcassidy2000/math/blob/e5ad8a5fd48525d4fe42301ebf751056ed58b2fb/research/shannon-one-triangle-elliptic-four-and-seven-anchors.md) applies, so four is sharp. The encoder can choose by root count, not by trace or number of positives.

## Three-position subfamily

Use q=1849, and encode a field element u+v theta as u+43v with theta²=2. The six short-Weierstrass coefficient pairs below are smooth. The two curves in each row give the same excess directed-triangle count over the regular shore baseline. The root-free curve is on the left; the one-root curve is on the right.

```
b  coefficients (a,b)  trace     coefficients (a,b)  trace      excess
0  (1107,1089)           83      (1708,100)            -42     1281399
1  (1828,1688)           73      (752,1391)              14     1281974
2  (496,1094)            75      (768,1720)              22     1281865
```

The first excess from the anchor recipe is 3k(q−k)/2+2(q−k); the second is [3k(q−k)+q−2k−1]/2 plus the selected position b. Holding the trace and number of roots as two different quantities is essential.

## Complete template obstruction

The 21 curves in the executable certificate suffice: ten root-free and eleven one-root. There is no need to realize a three-root input. For each root class enumerate all multisets of three color masks from 0 through 7, and all eight orientations on the three anchors. Sorting masks loses no wiring because the anchors can be relabeled. For each representative, calculate the count on every listed curve and discard recipes that already collide within their class. Every surviving recipe from class zero has an output in common with every surviving recipe from class one. There are respectively 48 and 96 surviving recipes; they give just two and eighteen distinct output sets. This is a certificate for every recipe in this template, not a sampling claim about recipes. The displayed witnesses are enough even though they need not exhaust the field's possible traces. Smaller boards can be padded with transitive sinks without altering the count.

Three archive comparisons: [Euclid's anchor budget](https://github.com/eliottcassidy2000/abstract-structures/blob/569239f1e15c7bfba6341bde72d46a13d5882434/abstract-concepts/elliptic-one-triangle-count-three-anchors.md) separates the local color rule from the global root-count choice; [Gauss's prime-field obstruction at 13](https://github.com/eliottcassidy2000/math/blob/924b371af74d21ba2c6658c27afa58c02827ec1f/research/gauss-elliptic-three-root-dependent-anchors-prime-fields.md) supplies the same finite signature audit across a different field; [Gilbreath's rank-marked witness fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/ffaa2697ef562a8b6edbab700d07dddf2c987669/concepts/exact-vs-noisy-traces/gilbreath-actual-prime-rank-marked-singleton-lanes.md) illustrate why actual witnesses within the marked fibers matter, rather than formal candidates allowed by a relaxed model. No global rank or prime-gap conclusion follows.

```js
const p=43,q=p*p,M=n=>((n%p)+p)%p;
const qr=new Set(Array.from({length:p},(_,i)=>i*i%p));
let D=2;while(qr.has(D))D++;
const mul=(x,y)=>{const a=x%p,b=x/p|0,c=y%p,d=y/p|0;return M(a*c+D*b*d)+p*M(a*d+b*c)};
const add=(x,y)=>((x%p+y%p)%p)+p*(((x/p|0)+(y/p|0))%p);
const times=(a,x)=>M(a*(x%p))+p*M(a*(x/p|0));
const sq=new Uint8Array(q);
for(let x=1;x<q;x++)sq[mul(x,x)]=1;
const cubes=Uint16Array.from({length:q},(_,x)=>mul(mul(x,x),x));
function stats(a,b) {
 if(!add(times(4,mul(mul(a,a),a)),times(27,mul(b,b))))return null;
 let r=0,k=0;for(let x=0;x<q;x++){let z=add(add(cubes[x],mul(a,x)),b);if(z===0)r++;else k+=sq[z]}
 return [r,q-r-2*k,k];
}

if(D!==2)throw Error("field chart");
function menu(q,r,ks){
 const set=[];for(let a=0;a<8;a++)for(let b=a;b<8;b++)for(let c=b;c<8;c++)for(let o=0;o<8;o++){
  const vv=ks.map(k=>{
   const w=[k,r,q-k-r],mask=[a,b,c],cnt=m=>w.reduce((s,v,i)=>s+(((m>>i)&1)*v),0);
   let T=(o===2||o===5)?1:0,j=0;
   for(const u of mask){let z=cnt(u);T+=z*(q-z)/2;}
   for(let i=0;i<3;i++)for(let h=i+1;h<3;h++,j++)T+=cnt((o>>j)&1?mask[i]&~mask[h]:mask[h]&~mask[i]);
   return T;
  });
  const ss=new Set(vv);if(ss.size===ks.length)set.push([[a,b,c,o],ss]);
 }
 return set;
}

const W=[[[1828,1688,888],[788,1292,924],[482,451,925],[594,835,957],[1018,482,959],[166,773,960],[340,627,961],[448,1683,962],[1738,1326,963],[1722,302,965]],[[605,935,912],[752,1391,917],[1089,63,922],[434,1581,923],[169,0,924],[1072,1514,925],[1682,1146,926],[208,139,931],[672,289,935],[419,1274,936],[1162,757,943]]];
const C=W.map((list,r)=>menu(q,r,list.map(([a,b,k])=>{
 const v=stats(a,b);if(!v||v[0]!==r||v[2]!==k)throw Error("bad curve");
 return k;
})));
const dedup=c=>new Map(c.map(([_,s])=>[[...s].sort((a,b)=>a-b).join(),s]));
if(C[0].length!==48||C[1].length!==96||dedup(C[0]).size!==2||dedup(C[1]).size!==18||
   C[0].some(a=>C[1].some(b=>[...a[1]].every(x=>!b[1].has(x)))))throw Error("anchor audit");
const samples=[[1107,1089,1708,100,83,-42,1281399],[1828,1688,752,1391,73,14,1281974],[496,1094,768,1720,75,22,1281865]];
samples.forEach(([a,b,c,d,t,u,T],i)=>{
 const A=stats(a,b),B=stats(c,d),k=A[2], l=B[2];
 if(A[0]!==0||B[0]!==1||A[1]!==t||B[1]!==u||
    3*k*(q-k)/2+2*(q-k)!==T||(3*l*(q-l)+q-2*l-1)/2+i!==T)
  throw Error("explicit collision");
});
```
