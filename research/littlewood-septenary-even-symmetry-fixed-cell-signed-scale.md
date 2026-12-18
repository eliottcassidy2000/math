# A single fixed cell detects even Fano symmetry, even with negative weights

Let D be the forced triple target for the width-39 problem. The [order-21 normalizer allows every positive scale from three](https://github.com/eliottcassidy2000/math/blob/5a24d6c29418f50290fbbcd25c100048c235313e/research/septenary39-singer-normalizer-all-scales-from-three.md). In contrast, **any Fano subgroup of even order forbids every odd scale, even for signed integer lifts**. For the cyclic subgroups of orders two and four, even scales are exactly the allowed signed scales. In particular order four costs a factor two, not the factor four obtained by naive averaging.

## A single-cell proof

Conjugate a Fano involution to the linear map with basis images (1,3,4). On the source points it acts as (2 3)(6 7), and on target line normals its inverse transpose is (1 3)(5 7). It fixes the source triple S={1,2,3} and the target triple R={2,4,6} as sets. The induced actions on S and R differ: one is a transposition and one is the identity. No fixed permutation row can transport S onto R, since a fixed row intertwines these two actions. All other permutation rows come in pairs and contribute an even number to this *fixed* cell whenever their multiplicities are invariant. But D(S,R)=1: S is a Fano line with normal 4, which R contains, so the extra line-to-line demand does not apply. Hence the scale must be even. Every subgroup of even order contains an involution, and the Fano involutions are conjugate. Negativity cannot change the parity argument.

The same test works for any finite action: when source and target marks are fixed as sets but carry inequivalent actions of a prime-order generator, any integral invariant transport on that cell is divisible by the order.

## The factor of two is exact for signed cyclic lifts of order four

There is an [unscaled signed integer lift without symmetry](https://github.com/eliottcassidy2000/math/blob/2810d86983f9c9f9a2f3a8d4b9e28a6c4e8d9756/research/hardy-septenary39-unscaled-signed-lattice-realization.md). Averaging by a sum of the two translates gives a signed invariant 2D for an involution; averaging over the four translates gives a signed invariant 4D for an order-four subgroup.

For the order-four orbit-sum matrix the rational rank is 111. To see this, the four two-row dimensions in the triple permutation module are 1,6,14,14. The left and right permutations on points and normals have identical cycle types. The trace on the rational transport space of a group element acting by left and right permutation is therefore the sum of squares of these four characters. The characters are differences of successive fixed-subset counts, yielding traces (429,1,13,1) on the four powers, and hence rank 111 after averaging.

Exact elimination modulo 4 finds 110 unit pivots and a nonzero even residual column. This says the 2-primary part of the saturation quotient is exactly one copy of ℤ/2, not ℤ/4 or larger. The class of D has order dividing four since 4D is in the signed invariant lattice. The single-cell obstruction makes its order nontrivial, so its order is exactly two. It follows that 2D is integrally realizable under order four with signed weights. No positivity conclusion is made for those even scales.

## Replay

```js
const V=[1,2,3,4,5,6,7], T=[];
const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
const idx=A=>A.reduce((n,x)=>n|1<<(x-1),0);
for(const a of V)for(const b of V)for(const c of V)if(a<b&&b<c)T.push([a,b,c]);
const ID=new Map(T.map((S,i)=>[idx(S),i]));
const desired=new Uint8Array(35*35).fill(1);
for(const [j,S] of T.entries()){
 if(!(S[0]^S[1]^S[2])){
  const u=V.find(x=>S.every(y=>!dot(x,y)));
  for(const [k,R] of T.entries())if(!R.includes(u)&&!(R[0]^R[1]^R[2]))desired[35*j+k]++;
 }else{
  const L=Array.from({length:4},()=>[]);
  for(const v of V)L[S.filter(i=>!dot(i,v)).length].push(v);
  desired[35*j+ID.get(idx(L[2]))]++;
  for(const a of L[1])for(const b of L[1])if(a<b)desired[35*j+ID.get(idx([L[0][0],a,b]))]++;
 }
}

const perms=[];function perm(R,A){if(!A.length){perms.push(R);return;}for(const x of A)perm([...R,x],A.filter(y=>y!==x));}perm([],V);
const cells=P=>T.map((S,j)=>35*j+ID.get(idx(S.map(x=>P[x-1]))));
function cyc(B){
 const g=V.map(x=>(x&1?B[0]:0)^(x&2?B[1]:0)^(x&4?B[2]:0));
 const gi=V.map(x=>g.indexOf(x)+1);
 const gt=V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))));
 const apply=P=>gi.map(x=>gt[P[x-1]-1]);
 const seen=new Set(),C=[],O=[],reps=[];
 for(const P of perms)if(!seen.has(P.join())){
  let Q=P,sz=0;const v=new Uint8Array(1225);
  do{seen.add(Q.join());sz++;for(const k of cells(Q))v[k]++;Q=apply(Q);}while(Q.join()!==P.join());
  C.push(v);O.push(sz);reps.push(P.join(""));
 }
 let h=0,ph=[],p=V;
 do{p=p.map(i=>g[i-1]);h++;
  const fix= [1,V.filter(x=>p[x-1]===x).length,V.flatMap(x=>V.filter(y=>x<y).map(y=>[x,y])).filter(([x,y])=>idx([x,y])===idx([p[x-1],p[y-1]])).length,T.filter(S=>idx(S)===idx(S.map(x=>p[x-1]))).length];
  let trace=fix.reduce((z,v,i)=>z+(v-(fix[i-1]??0))**2,0);ph.push(trace);
 }while(p.join()!==V.join());
 return {h,dim:ph.reduce((z,h)=>z+h,0)/h,O,C,reps};
}

function lin4(C,d){
 const L=[],F=[];
 function sub(a,b,h){for(let j=0;j<a.length;j++)a[j]=(a[j]-h*b[j]+16)%4;}
 function red(a){for(let i=0;i<L.length;i++)if(a[L[i]])sub(a,F[i],a[L[i]]);return a;}
 for(const v of C){const a=red(v.map(x=>x%4)),k=a.findIndex(x=>x&1);if(k<0)continue;if(a[k]===3)for(let j=0;j<a.length;j++)a[j]=3*a[j]%4;L.push(k);F.push(a);}
 const residual=C.map(v=>red(v.map(x=>x%4))).find(v=>v.some(Boolean));
 const z=red(d.map(x=>2*x%4));
 return [L.length,residual?.findIndex(x=>x!==0)??-1,z.some(Boolean),residual&&z.every((x,i)=>x===residual[i])];
}
const a=cyc([1,3,4]),b=cyc([1,3,6]);
if(a.h!==2||a.dim!==221||b.h!==4||b.dim!==111)throw Error("trace");
if(a.C.some(c=>c[20]%2)||desired[20]!==1)throw Error("fixed-cell obstruction");
if(JSON.stringify(lin4(b.C,desired))!=="[110,2,true,true]")throw Error("order-four elementary divisor");
```
