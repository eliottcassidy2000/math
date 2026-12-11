# Exact compatible trace weights exclude the six-active-column Frankl branch

Use the same assumptions as [Euclid's remaining matching branch](https://github.com/eliottcassidy2000/math/commit/3eed31742820b7069ee7709c65818638bd6c913e/05-knowledge/results/euclid_frankl161_six_column_matching_ground_at_most16_20261211.md): antichain/no-triple seven-edge projection, two degree-77 witnesses, projected ground g≥14, and 154 projected rows required. [Shannon](https://github.com/eliottcassidy2000/math/commit/ea73d47fc8e390eb14d00696920e159d1492caba) reduces six active columns to the three-edge matching and g≤19; Euclid excludes g≥17. Here the exact local mark loads leave positive combined surpluses **8, 72, 144** over the permitted degree caps at g=14,15,16. Thus six active columns are impossible throughout this branch. No claim is made about fewer active columns or the universal 161 bound.

## Replace only the local oracle in the existing certificate

Euclid's terminal inequality and weights 4:1 (active to inactive) are unchanged. Its local tables compress a ternary bank and then estimate the active load using only the number of masks per projection. Compression controls those counts but need not preserve the number of physically occupied endpoints. In the last three grounds it is affordable to keep the **actual compatible row family and exact load**, rather than minimizing each of those attributes separately.

For a fixed inactive trace, write an independent row using three labels per matching pair: 0=blank, 1=left, 2=right. The set B of actual independent witness-free rows is closed under compatible union: the input family is union-closed, and a compatible union stays in the same trace and has no full edge. In a slicing of B by its first symbol, let A,L,R be subsets of the remaining 3² words, corresponding to blank, left, right. Each slice is compatible-union closed. Compatible joins of A with L must land in L, and joins of A with R in R. Joins of L with R conflict on the first coordinate, so impose no condition on B. These criteria are necessary and sufficient for compatible-union closure in the cube. Enumerating such slices and cross joins gives **41,054,146** families including the empty one.

For every proper subset K of surviving coordinates, project B onto K and take its compatible union closure. Filling all other pairs realizes each resulting mask in both singleton witness layers, as in [the exact compatible-join rule](gauss_frankl_compatible_joins_rank_preserving_compression_20261211.md). Its active occupancy is exactly 6−2|K| plus its number of nonblank symbols. Its inactive part is exactly the original trace. Apply the same baseline/cheap rules as Euclid: drop K=∅ for the empty/full traces and the co-singleton inactive trace; in the full trace, only blank survives the expensive filter when |K|=1. The empty trace only admits banks of active rank at least 3; a trace of size 1 or 2 requires corresponding active rank at least 2 or 1. Each of the six trace types uses these exact filters.

For each type and each pair (z,b), retain the minimum of 4A+I, with z the number of certified expensive masks, b the exact independent row count, A the sum of their active occupancies, and I the active occupancy in B itself. The inactive charge at trace size r is r(4z+b). This reduces the exact local census to state counts 19,139,189,193,193,207 in the six types. In the unchanged terminal test, total true expensive masks Z still range over all integers Z≥z; no claim is made that these local joins exhaust other forced closures. Different traces have disjoint local masks, and ignoring interactions between them relaxes the feasibility test. Thus the computed lower surplus remains valid for actual families.

The final relaxed minima occur even with b=0 (then z=0). This is allowed: the width bound also has to exclude profiles supported entirely by the baseline, edge-containing rows and marked layers. Keeping |B| and occupied load joint is precisely what makes the other relaxed options no better.

## Exact replay

The first routine enumerates compatible-closed local banks in actual endpoint labels. The second is the same finite weighted terminal test as in Euclid's cited proof, with the new table substituted.

```js
function exactTypes(){
 const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
 const A=[], B=[], min=[], occ=[], fp=[], cl=[];
 const join=Array.from({length:9},(_,a)=>Array.from({length:9},(_,b)=>{
   let z=0;for(let t=0;t<2;t++){let x=a%3,y=b%3;a=(a/3)|0;b=(b/3)|0;if(x&&y&&x!==y)return -1;z+=(x||y)*3**t;}return z;
 }));
 for(let m=0;m<512;m++){
   let a=0,b=0,q=0,l=2,F=[];
   for(let i=0;i<9;i++)if(m>>i&1){const x=i%3,y=i/3|0;const k=+!!x+ +!!y;a|=1<<x;b|=1<<y;q+=k;l=Math.min(l,k);F.push(i);}
   A.push(a);B.push(b);min.push(l);occ.push(q);fp.push(F);
   let n=m,z;do{z=n;for(let i=0;i<9;i++)if(n>>i&1)for(let j=i+1;j<9;j++)if(n>>j&1&&join[i][j]>=0)n|=1<<join[i][j];}while(n!==z);
   cl.push(n);
 }
 const allowed=cl.map((x,i)=>x===i?i:-1).filter(x=>x>=0);
 const ok=new Uint8Array(512*512);
 for(const a of allowed)for(const b of allowed){
   ok[a*512+b]=+fp[a].every(x=>fp[b].every(y=>join[x][y]<0||(b>>join[x][y]&1)));
 }
 const P=Array.from({length:512},(_,m)=>pop(m)), T=Array.from({length:6},()=>new Map());
 const pc=cl.map(m=>[P[m],2*P[m]+occ[m]]);
 const one=Array.from({length:8},(_,m)=>[P[m],4*P[m]+pop(m&6)]);
 let boxes=0;
 for(const a of allowed)for(const b of allowed)if(ok[a*512+b])for(const c of allowed)if(ok[a*512+c]){
  const n=P[a]+P[b]+P[c];
  const k=Math.min(a?min[a]:3,b?1+min[b]:3,c?1+min[c]:3);
  const l1=+!!a+2*!!b+4*!!c,l2=A[a]|A[b]|A[c],l3=B[a]|B[b]|B[c];
  const pair=[pc[A[a]|A[b]<<3|A[c]<<6],pc[B[a]|B[b]<<3|B[c]<<6],pc[a|b|c]];
  const oneF=one[l1],oneG=one[l2],oneH=one[l3];
  const z=pair[0][0]+pair[1][0]+pair[2][0], w=pair[0][1]+pair[1][1]+pair[2][1];
  const rawZ=z+oneF[0]+oneG[0]+oneH[0],rawW=w+oneF[1]+oneG[1]+oneH[1];
  const cheapZ=(l1&1)+(l2&1)+(l3&1);
  for(let kind=0;kind<6;kind++){
    if(k<[3,2,1,0,0,0][kind])continue;
    const zz=kind===5?z+cheapZ:rawZ+([1,2,3].includes(kind)?+!!n:0);
    const aa=kind===5?w+4*cheapZ:rawW+([1,2,3].includes(kind)?6*!!n:0);
    const x=100*zz+n, val=4*aa+occ[a]+occ[b]+occ[c]+P[b]+P[c],cur=T[kind].get(x)??Infinity;
    if(val<cur)T[kind].set(x,val);
  }
  boxes++;
 }
 console.log({boxes,types:T.map(x=>x.size)});
 return T;
}
function checkWeight(g,w,v,types){
 const R=g-8,s=64-g,base=1024;
 const choose=(n,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return Math.round(x);};
 let D=new Map([[0,0]]);
 for(let r=0;r<=R;r++){
   const kind=r===0?0:r===R?5:r===R-1?4:r===1?1:r===2?2:3;
   const opts=[...types[kind]].map(([k,u])=>{let z=Math.floor(k/100),b=k%100;return [z,b,w*u+v*r*(4*z+b)];});
   for(let j=0;j<Math.min(s>>1,choose(R,r));j++){
    const N=new Map(D);
    for(const [k,a] of D){const z=k>>10,b=k&1023;
     for(const [zz,bb,aa] of opts)if(z+zz<=s>>1){
      const l=base*(z+zz)+b+bb;
      const value=a+aa;if(value<(N.get(l)??Infinity))N.set(l,value);
     }
    }D=N;
   }
 }
 let best=Infinity, witness;
 for(const [k,a]of D){
  const z=k>>10,b=k&1023;
  for(let c=0;c<=Math.min(g-2,s-2*z);c++){
 for(let Z=z;Z<=Math.floor((s-c)/2);Z++){
   const de=Math.max(Z,Math.ceil((s-(g-2))/3),Math.ceil((2*s-g+2-c-Z)/4));
 if(c+Z+de>s||156-g+c+b-de+Z<154)continue;
   const l= w*(6*(13+2*g+2*c-b)-3*Math.min(c,6)-456+6*(de-Z))
          +v*(R*(2*g-1+2*c-b)-3*Math.min(c,R)-76*R+R*(de-Z))+a+Math.min(8*w,6*Math.min(w,v)+6*w+R*v)*(Z-z);
   if(l<best){best=l;witness={z,Z,b,c,a,de};}
   }
  }
 }return [best,witness];
}
const T=exactTypes();
const got=[14,15,16].map(g=>checkWeight(g,4,1,T)[0]);
console.log(got);
if(JSON.stringify(got)!=="[8,72,144]")throw Error(got);
```
