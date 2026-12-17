# Modulus 20: the optimum slope has a 59-row primitive block, with 3,120 variants

In the prepared four-bit mask model, the [fractional rate](https://github.com/eliottcassidy2000/math/blob/942a70ceb99311dba69fb810c119c4c1abb5841f/research/heraclitus-gilbreath-four-mask-fixed-modulus-all-distance-spectrum.md) at modulus 20 is 59/42. The published bank uses 118 rows at distance 84. **The primitive exact-slope bank has 59 rows and distance 42. There are exactly 3,120 multiplicity vectors there, up to equal report partitions and order of reads.** At distance D=42k the exact number of such vectors is
    (5k+1)(3k+1) Σ_{v=ceil(9k/2)}^{9k} (11k−v+1)(2v−9k+1).
Thus saturation has a five-parameter family, in contrast to [the unique modulus-four profile](https://github.com/eliottcassidy2000/math/blob/efb4498509bc4a85a673d2c07e74b873a4526e67/research/gilbreath-mod-four-exact-fractional-saturation-period-24.md). Distances not divisible by 42 cannot have length equal to the exact rational slope, and their rounding is not calculated here.

## The five parameters

A query is named by address s and guard g. Let c_0,…,c_19 be multiplicities on the following partition representatives, all other types having multiplicity zero:
    (9,5) (10,7) (11,7) (12,7) (13,7) (13,9) (13,10) (13,11) (13,12) (13,13)
    (13,14) (14,11) (14,13) (14,14) (14,15) (15,7) (15,11) (15,13) (15,14) (15,15)
Then all optimal vectors are exactly
    (2k,3k,12k,0,0,11k−r−v,2v−9k−u,0,5k−a,r,0,15k−v,v−k,18k−2v,v,0,u,a,3k−b,b)
where ceil(9k/2)≤v≤9k, 0≤r≤11k−v, 0≤u≤2v−9k, 0≤a≤5k, 0≤b≤3k, all integral. This gives the count immediately.

## Certificate and replay

Use Heraclitus's dual pair weights W below. Each row separates weight at most 84, and the weights sum to 118. Equality forces only tight query types (the displayed 20) and distance exactly 42k on all witness pairs. Those equations plus the length equation have rank 13 on the other 13 coordinates when c_3=q,c_9=r,c_14=v,c_15=w,c_16=u,c_17=a,c_19=b are fixed. Their solution is the displayed vector but with entries 1,2,3,15 replaced by 3k−w,12k−q,q,w. The pair (14,15) then has distance 42k−q−w, forcing both to zero. Nonnegativity gives the five stated ranges. All other pair conditions hold on this polytope: to verify, fix k=2 and check the 32 vertices given by v=9 or 18 and the independent box extremes of r,u,a,b at those v. Every linear functional minimizes at one of these vertices (take box endpoints first, then minimize a linear function of v). Homogeneity handles all k.

```js
const W=[[6,14,14],[0,8,4],[9,13,18],[1,15,2],[9,15,10],[3,13,8],[4,7,12],[0,12,6],[0,2,6],[7,15,4],[1,11,6],[3,15,12],[8,9,16]];
const read=(s,g,n)=>Array.from({length:4},(_,j)=>j).reduce((y,j)=>y*(((n&g)>>j&1)?Math.max(1,s+1-4*j):1)%20,1);
const P=[];for(let a=0;a<16;a++)for(let b=a+1;b<16;b++)P.push([a,b]);
const T=[],seen=new Set;
for(let s=0;s<16;s++)for(let g=0;g<16;g++){
 const f=Array.from({length:16},(_,n)=>read(s,g,n));
 const sig=P.map(([a,b])=>+(f[a]!==f[b])).join('');
 if(seen.has(sig))continue;seen.add(sig);
 const weight=W.reduce((z,[a,b,w])=>z+w*(f[a]!==f[b]),0);
 if(weight>84)throw Error('dual');
 if(weight===84)T.push([s,g]);
}
if(String(T)!=='9,5,10,7,11,7,12,7,13,7,13,9,13,10,13,11,13,12,13,13,13,14,14,11,14,13,14,14,14,15,15,7,15,11,15,13,15,14,15,15')throw Error('types');
const R=(a,b)=>T.map(([s,g])=>+(read(s,g,a)!==read(s,g,b)));
const E=W.map(([a,b])=>R(a,b));E.push(T.map(()=>1));
const free=[3,9,14,15,16,17,19];
const A=E.map(r=>r.filter((_,j)=>!free.includes(j)));
const mod=x=>((x%101)+101)%101;
let rank=0;
for(let j=0;j<13;j++){
 const i=A.findIndex((r,i)=>i>=rank&&r[j]);if(i<0)continue;
 [A[i],A[rank]]=[A[rank],A[i]];
 const v=A[rank][j],inv=Array.from({length:100},(_,i)=>i+1).find(w=>mod(w*v)===1);
 A[rank]=A[rank].map(x=>mod(x*inv));
 for(let i=rank+1;i<A.length;i++){const c=A[i][j];A[i]=A[i].map((x,k)=>mod(x-c*A[rank][k]));}
 rank++;
}
if(rank!==13)throw Error('rank');
const X=(k,q,r,v,w,u,a,b)=>[2*k,3*k-w,12*k-q,q,0,11*k-r-v,2*v-9*k-u,0,5*k-a,r,0,15*k-v,v-k,18*k-2*v,v,w,u,a,3*k-b,b];
const dot=(r,x)=>r.reduce((s,v,i)=>s+v*x[i],0);
const basis=Array.from({length:8},(_,j)=>X(...Array.from({length:8},(_,i)=>+(i===j))));
for(let j=0;j<8;j++){
 const x=basis[j];if(E.some((r,i)=>dot(r,x)!==(j===0?(i===E.length-1?59:42):0)))throw Error('affine solution');
 if(dot(R(14,15),x)!==([42,-1,0,0,-1,0,0,0][j]))throw Error('two exclusions');
}
for(const v of [9,18])for(const r of [0,22-v])for(const u of [0,2*v-18])for(const a of [0,10])for(const b of [0,6]){
 const x=X(2,0,r,v,0,u,a,b);
 if(x.some(n=>n<0)||P.some(p=>dot(R(...p),x)<84))throw Error('polytope');
}
```

This is a finite mask result; no prime-occurrence hypothesis is made.
