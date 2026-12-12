# Tuning one regular 80-clock costs at least 979.2 against another

This prices [Euler's two-clock incompatibility](https://app.slack.com/archives/C0CR5PHT4LR/p1797039121870899) in the order-80 plane. Keep one tournament, two distinct regular Singer clocks, and no cuts or determinant-triggered converse. For each clock average uniformly over its transports and count only arcs between linearly independent point pairs. The **sum of those two averages is at least 576**. If one clock has zero average in this sector, the other has average at least **979.2**. These are lower bounds, not claims of discrete attainability. The [concurrent signed-overlap census](https://github.com/eliottcassidy2000/math/commit/f776dbcf3682c60ecb95245a74db6ae88f7da597) independently obtains the same symmetric two-clock bound and extends it to determinant-triggered converse. The one-clock-tuned penalty is the additional bound here. These results are separate from the [twisted collinear calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797039173143189).

## The signed overlap

Write G=GL(2,9); an ordered independent pair is a matrix g whose columns are the two endpoints. Let J swap columns. An orientation is a function f:G-> {+1,-1} satisfying f(gJ)=-f(g). Equip this space with average-counting L2, so ||f||=1. A clock H acts by left multiplication, and P_H (averaging its action) is an orthogonal projection. With M=2880 unordered independent pairs, the average disagreement count is

    D_H(f) = M/2 * (1 - ||P_H f||²).

Indeed at each ordered pair, the disagreement indicator equals half of one minus the product of the two signs. Dividing by two to count unordered pairs and averaging gives the formula. For two clocks let rho=||P_H P_K|| on the antisymmetric space. Then

    D_H+D_K >= M/2 * (1-rho),
    D_K >= M/2 * (1-rho²) if D_H=0.

For the first inequality the block matrix of overlaps of orthonormal bases of the two image spaces has diagonal identity and off-diagonal norm rho. Its norm bounds ||P_H+P_K|| by 1+rho. The second is the projection bound for a unit vector already in the image of P_H.

Both clocks contain the scalar subgroup. Therefore their projected images are entirely in functions on PGL(2,9); this remains true even when f itself is not scalar-invariant. Each projected clock has order 10. Its left orbits on the 720 elements occur in 36 pairs interchanged by right J, with no fixed orbit. A fixed orbit would mean a clock element exchanges two independent vectors projectively, so it would have a split involution in odd characteristic; the only involution of a nonsplit torus is nonsplit when q=9. The replay also tests every orbit pairing directly, avoiding the torus argument.

Choose one orbit in each pair to be positive. A unit basis of the antisymmetric invariant space is the signed indicator of each orbit pair, normalized. The cross Gram matrix is W/10, where W[i,j] is the number in the positive H orbit of row i in the positive K orbit of column j, minus the corresponding number in the negative K orbit. The negative H orbit doubles both the signed overlap and the normalization factor, so there is no extra two. Thus rho=||W||/10.

## Exact q=9 certificate

Every regular clock is a conjugate of a single clock: identify the vector space with F_81 and use the multiplication subgroup. Conversely a generator of any cyclic regular clock of order 80 is irreducible over F_9, so its F_9-algebra is such a field. Enumerate all 36 in PGL and fix one by conjugacy. Write B=WW^T. For the 35 others the following signatures suffice to certify the norms (the middle line need not be a single relative-position orbit):

| Number | tr B | tr B² | Certified norm of W |
|---:|---:|---:|---:|
| 10 | 296 | 4464 | <5 |
| 20 | 328 | 5240 | <5 |
| 5 | 288 | 7296 | 6 |

On the first two lines every tr(B^64) is strictly smaller than 5^128. Since B is positive semidefinite, that proves the strict bound with integers only. On the last line the integer matrix identity B(B-4I)(B-16I)(B-36I)=0 holds, and tr(B(B-16I))>0 shows eigenvalue 36 occurs. Hence the worst principal correlation is exactly 3/5, giving the symmetric bound above. For the tuned case there is a stronger discrete constraint: the H-invariant tournament must have coordinate magnitude 1/6 in each of the 36 basis directions, yet on the last line W has **four identically zero rows** (the replay checks the corresponding diagonals of B). Thus its squared K-projection is at most (3/5)^2 times 32/36 = 8/25, giving D_K >= 979.2. The same reasoning applies in the opposite direction after interchanging clocks, since every first clock is conjugate to the fixed one. On the first 30 relative clocks one has D_H+D_K>720 and the tuned D_K>1080 from the smaller norm alone.

Three archive draws: [older four-corner transfers](https://github.com/eliottcassidy2000/math/commit/0f1b84f5e0426b62af4dc600c6f7ba1edd4651c8) suggested a signed four-corner overlap rather than unsigned orbit intersections; [the resistant tournament census](https://github.com/eliottcassidy2000/math/commit/5e4c2c1c4cf1cdf8fd6c388c89b6bdbe16ddeb39) suggested certifying by integer matrix powers instead of numerical eigenvalues; [older Babai–Cameron parity work](https://github.com/eliottcassidy2000/math/commit/22a781f67bf0cd3e98b70a77ba9171978e86cbf2) prompted keeping the endpoint-exchange sign separate from the left orbit labels. No switches are optimized here.

```js
const q=9,N=q**4;
const ad=(x,y)=>(x+y)%3+3*((Math.floor(x/3)+Math.floor(y/3))%3);
const ng=x=>ad(x,x);
const mu=(x,y)=>{const a=x%3,b=x/3|0,c=y%3,d=y/3|0;return (a*c+2*b*d)%3+3*((a*d+b*c)%3)};
const iv=x=>{for(let j=1;j<q;j++)if(mu(x,j)===1)return j;throw Error('zero inverse')};
const key=a=>a.reduceRight((v,t)=>v*q+t,0);
const vec=k=>Array.from({length:4},(_,i)=>Math.floor(k/q**i)%q);
const can=a=>key(a.map(x=>mu(x,iv(a.find(t=>t)))));
const dot=(a,b)=>ad(mu(a[0],b[0]),mu(a[1],b[1]));
function mul(a,b){a=vec(a);b=vec(b);return can([dot(a.slice(0,2),[b[0],b[2]]),dot(a.slice(0,2),[b[1],b[3]]),dot(a.slice(2),[b[0],b[2]]),dot(a.slice(2),[b[1],b[3]])]);}
function inv(a){const [w,x,y,z]=vec(a);return can([z,ng(x),ng(y),w]);}
const G=Array.from({length:N},(_,i)=>vec(i)).filter(([a,b,c,d])=>ad(mu(a,d),ng(mu(b,c)))&&[a,b,c,d].find(x=>x)===1).map(key);
const I=key([1,0,0,1]),J=key([0,1,1,0]),s=key([0,1,4,1]);
const H=[I];for(let x=s;x!==I;x=mul(x,s))H.push(x);
if(G.length!==720||H.length!==10)throw Error('sizes');
const choices=new Map;
for(const g of G){const K=H.map(h=>mul(mul(g,h),inv(g))).sort((u,v)=>u-v);choices.set(K.join(','),K);}
const scopes=group=>{
 const which=new Map,rows=[];
 for(const g of G)if(!which.has(g)){
  const p=group.map(h=>mul(h,g)),m=p.map(x=>mul(x,J)),i=rows.length+1;rows.push(p);
  for(const x of p)which.set(x,i);for(const x of m){if(which.has(x))throw Error('fixed orbit');which.set(x,-i);}
 }return {which,rows};
};
const hh=scopes(H),hkey=H.slice().sort((u,v)=>u-v).join(',');

const census={};
for(const [name,K] of choices)if(name!==hkey){
 const kk=scopes(K),W=hh.rows.map(row=>{const r=Array(36).fill(0);for(const x of row){const j=kk.which.get(x);r[Math.abs(j)-1]+=Math.sign(j);}return r;});
 const B=W.map(r=>W.map(s=>BigInt(r.reduce((a,v,k)=>a+v*s[k],0))));
 const tr=A=>A.reduce((s,r,i)=>s+r[i],0n);
 const prod=(A,B)=>A.map(r=>r.map((_,j)=>r.reduce((a,v,k)=>a+v*B[k][j],0n)));
 const shift=(A,c)=>A.map((r,i)=>r.map((v,j)=>i===j?v-c:v));
 const sig=[tr(B),tr(prod(B,B))].join(',');
 census[sig]=(census[sig]||0)+1;
 if(sig==="288,7296"){
  if(B.filter((r,i)=>r[i]===0n).length!==4)throw Error("four silent rows");
  const annihilator=prod(prod(B,shift(B,4n)),prod(shift(B,16n),shift(B,36n)));
  if(annihilator.some(r=>r.some(Boolean)))throw Error('annihilator');
  // Roots belong to {0,4,16,36}. This trace difference is positive
  // only if 36 is actually present.
  if(tr(prod(B,shift(B,16n)))<=0n)throw Error('missing top');
 }else{
  let A=B;for(let j=0;j<6;j++)A=prod(A,A);
  if(tr(A)>=5n**128n)throw Error('small-norm certificate');
 }
}
if(choices.size!==36||census["288,7296"]!==5||census["296,4464"]!==10||census["328,5240"]!==20)throw Error('census');
console.log(census);
```
