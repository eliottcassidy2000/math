# Exact census of optimal signed triple banks in rank five

The [35-entry sparse bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8b1934e9b9b205f90a4ca9d5ae69ac302d9efebf/research/riemann-rank-five-six-erasure-optimal-row-load-three.md) consists of the five unit rows and one signed row on each of the ten triples of coordinates. Normalize the first coefficient of each triple to +1. Of the 4^10 labeled signings, **586,480** survive six erasures modulo 3, and **585,840** survive six erasures over the integers. The gap of 640 signings is entirely a characteristic-five obstruction.

Up to permuting the five coordinates and changing their signs (renormalizing row signs), the mod-three winners form **341 classes** and the integer winners form **339**. The two excluded classes have sizes 160 and 480. For instance, take the first lexicographically ordered triple coefficient positive, and use three negative pairs on triples 034, 134, 234 (zero-based); all other triples are fully positive. It passes modulo three. The functional (2,2,2,1,1) modulo five kills nine triple rows, enough to defeat the six-erasure guarantee.

## Why the finite verification suffices

For each prime q, a bank fails iff a nonzero linear functional vanishes on at least nine rows. It is sufficient to test one normalized representative per projective line of functionals. Each signing has every possible mod-two rank-five sparse support; any nine of its rows already span modulo 2, since the binary rows are the affine hyperplane of odd parity with the all-one row removed. Hence any nine-row set has a nonzero integral minor. All five-row determinants have absolute value at most 3^(5/2)<16 by Hadamard, so a deficient prime must be one of 2,3,5,7,11,13. Passing all six tests implies every nine rows generate the whole integer lattice, by the index criterion.

The modulo-three scan keeps only functionals that could kill nine rows under some assignment. As signs are added, its number of vanishing rows can only increase, so reaching nine prunes a branch. The remaining labels are partitioned into signed-coordinate orbits, and one test per orbit suffices. The modulo-three and modulo-five counts were also reproduced without any orbit quotient (96 and 160 potentially obstructing functionals respectively). The orbit test accounts for all six primes.

```js
const P=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let k=j+1;k<5;k++)P.push([i,j,k]);
const id=new Map(P.map((a,i)=>[a.join(),i]));
function* forms(q){
 for(let p=0;p<5;p++)for(let k=0;k<q**(4-p);k++){
  let v=k,x=Array(5).fill(0);x[p]=1;
  for(let j=p+1;j<5;j++){x[j]=v%q;v=Math.floor(v/q);}
  yield x;
 }
}
function kill(x,j,s,q){
 const [i,k,l]=P[j];
 return +((x[i]+(s&1?-1:1)*x[k]+(s&2?-1:1)*x[l])%q===0);
}
const T=[];
for(const x of forms(3)){
 const z=x.filter(t=>t===0).length;
 const a=P.map((_,j)=>Array.from({length:4},(_,s)=>kill(x,j,s,3)));
 if(a.reduce((v,b)=>v+Math.max(...b),z)>8)T.push({a,z});
}
const z=Uint8Array.from(T,t=>t.z);
const hits=P.map((_,j)=>Array.from({length:4},(_,s)=>T.flatMap((t,i)=>t.a[j][s]?[i]:[])));
const good=new Set;
function enumerate(j,m){
 if(j===10){good.add(m);return;}
 for(let s=0;s<4;s++){
  const a=hits[j][s];if(a.some(i=>z[i]===8))continue;
  for(const i of a)z[i]++;enumerate(j+1,m+(s<<(2*j)));for(const i of a)z[i]--;
 }
}
enumerate(0,0);
if(T.length!==96||good.size!==586480)throw Error("ternary");
const perm=[];
function perms(w){
 if(w.length===5){perm.push(w);return;}
 for(let i=0;i<5;i++)if(!w.includes(i))perms([...w,i]);
}
perms([]);
let n=0,pass=0,total=0;const bad=[];
for(const m of good){
 const orbit=new Set();
 for(const p of perm)for(let f=0;f<32;f+=2){
  let g=0;
  for(let i=0;i<10;i++){
   const s=(m>>(2*i))&3;
   const a=P[i].map((v,j)=>[p[v],((f>>v)&1)^(j?((s>>(j-1))&1):0)]).sort((u,v)=>u[0]-v[0]);
   const k=id.get(a.map(u=>u[0]).join());
   g|=((a[0][1]^a[1][1])+2*(a[0][1]^a[2][1]))<<(2*k);
  }
  orbit.add(g);
 }
 for(const g of orbit)if(!good.delete(g))throw Error("bad orbit");
 n++;
 const fail=[];
 for(const q of [2,3,5,7,11,13])for(const x of forms(q)){
   let v=x.filter(t=>t===0).length;
   for(let j=0;j<10;j++)v+=kill(x,j,(m>>(2*j))&3,q);
   if(v>=9){fail.push(q);break;}
 }
 if(!fail.length){pass++;total+=orbit.size;}else bad.push([orbit.size,...fail]);
}
if(n!==341||pass!==339||total!==585840||
 JSON.stringify(bad.sort((a,b)=>a[0]-b[0]))!==JSON.stringify([[160,5],[480,5]]))
 throw Error("all-prime census");
```

This counts signings on one specified optimal support, not arbitrary integer banks or Frobenius gluing.
