# Cyclic gain-star orbits and the native order-eight deletion defect

The [unmarked switching question](https://github.com/eliottcassidy2000/math/commit/5af0428b248de68f260f26fb0af8fbfce1e0cea8) has two separate arithmetic issues. First, a marked extension law can require division even on one switching class. Second, deleting vertices from actual unmarked integral combinations can lose Smith directions. Here is a complete cyclic calculation for the first, and an exact order-eight result for the second.

## Every orbit size of the cyclic star action

Let p be odd, A a skew F_p-gain board on m≥3 labeled vertices, and σ the full cyclic rotation. Suppose its **switching class** is fixed by σ. Switching adds δs, where δs(u,v)=s(v)−s(u); write σA−A=δs. New marked star choices form the affine space F_p^m / constants. After a choice of sign for the star direction, its σ-action is x↦σx+s. The sign does not affect the counts below. If p divides m, S=Σs is a well-defined element of F_p, unchanged by changing the gauge or adding a constant to s.

For d dividing m, write ℓ=m/d. Then the number of stars fixed by σ^d is

    p^(d−1)   if p does not divide ℓ;
    p^d       if p divides ℓ and S=0;
    0         if p divides ℓ and S≠0.

Indeed, the correction s_d is a sum of d consecutive rotates of s. There are d coordinate cycles for σ^d; each has length ℓ, and on every such cycle the sum of s_d is S. The fixed-point equations before quotienting by constants therefore permit exactly one residual constant if p∤ℓ, all p constants if p|ℓ and S=0, and none in the remaining case. For each permissible constant there are p^d coordinate solutions, or p^(d−1) after the quotient. Möbius inversion gives the number of stars of exact period d from these fixed counts; divide by d for the number of orbits. Thus this determines the entire size distribution, not just whether an invariant extension exists.

For p|m the invariant switching classes are equidistributed among the p monodromies S. To see that S is surjective, use the literal increasing-order gain A_(i,j)=1 for i<j and skew-symmetry otherwise. The rotate changes only edges incident to the wrapped endpoint and has correction concentrated at that endpoint with gain 2. The kernel of S consists exactly of classes with an invariant representative, by the d=1 case of the fixed point equation. The space of invariant skew edge arrays has dimension floor((m−1)/2): one per non-antipodal distance, with zero gain at the even antipode. Its invariant coboundary subspace has dimension one if p|m (affine potentials on the cyclic order modulo constants), and zero otherwise. These facts give p^floor((m−1)/2) rotation-fixed switching classes in total, including when p∤m.

The literal increasing-order gain also has full switching automorphism group C_m: triangle sums encode the oriented circular order as ±1, and precisely rotations preserve that order. On this board the minimal p-part of the denominator of an invariant star law of total mass one is exactly p^v_p(m), even if signed weights are allowed. Every star orbit length is divisible by that power, and the tame rotation subgroup fixes stars, giving orbits of exactly that size. Thus averaging over one such orbit attains the bound. This extends [Euclid's independent prime-power obstruction](https://github.com/eliottcassidy2000/math/commit/bea165cce951f3b0ec0bc24074d880549149ae3b) to exact orbit data, all clock lengths, and both monodromy sectors. It is not an obstruction to arbitrary linear sections on unmarked class modules.

## A second dyadic direction at order eight

At p=2 and m=8 the unmarked switching class counts at levels 0,…,8 are

    1, 1, 1, 2, 3, 7, 16, 54, 243.

Take all positive deletion depths, with multiplicities of cards. The rational visible rank is 54 by the away-from-prime splitting (one-deletion is surjective over Q, and all higher deletions factor through it there). The nonzero local Smith factors for the **full bank** at 2 are 52 units and two factors of valuation exactly one. Thus even using all depths leaves (Z/2)^2 on the saturated image. By comparison one deletion has 39 units, thirteen valuation-one factors, and one each of valuations two and three.

The bank {1,2,4,8} attains the full-bank recovery lattice over Z_2. Each of these four depths is forced if one wants this closest achievable recovery lattice. In fact allowing all other depths except one of 1,2,4,8 gives respective ranks mod 2 of 16,42,50,51, strictly below 52. This extends [Kaczynski's one-direction order-four and order-six obstructions](https://github.com/eliottcassidy2000/math/commit/8a6f7d086dfcce1d116458cd92db0aec680e0706). The ternary order-seven case has no extra obstruction: {1,3} has 120 unit factors at 3, while one deletion has 118 units and two factors of valuation one, independently agreeing with Euclid.

One precise interpretation of the recovery lattice is the row span in the dual input module: adding more depths adds rows. Over Z_2, both the four-depth row span and the full row span sit with the same index four in their common rational saturation. Hence the inclusion of row spans is equality, not merely equality of ranks.

## Exact replay

Star cycles are checked directly on 292,102 states across several odd-prime clocks. For deletions a gauge is fixed by making the arcs from vertex zero vanish. Relabeling and re-normalizing enumerate the orbit by adjacent swaps; all subset cards are counted in the resulting catalogue. The fast routine uses disjoint digit chunks for permutations fixing zero, and uses digitwise gain addition for the swap of zero and one. Modular pivoting chooses the smallest valuation among remaining entries, so the recorded pivots give the integral local factors. The exact rational visible ranks bound the number of nonzero factors; all are found strictly below the chosen precision.

```js
function starReplay(){
 let stars=0,checks=0;
 for(const [p,m] of [[3,3],[3,4],[3,6],[3,8],[3,9],[5,5],[5,6],[5,7],[7,7]])for(let mon=0;mon<2;mon++){
  const Q=p**(m-1),state=new Int32Array(Q).fill(-1),H={},mod=a=>(a%p+p)%p;
  function go(h){const X=[0];for(let i=0;i<m-1;i++){X.push(h%p);h=Math.floor(h/p);}
   const t=X[m-1]+mon;let out=0,a=1;for(let j=0;j<m-1;j++){out+=a*mod(X[j]-t);a*=p}return out
  }
  for(let u=0;u<Q;u++)if(state[u]<0){const cyc=[];let v=u;do{cyc.push(v);state[v]=0;v=go(v)}while(v!==u);for(let x of cyc)state[x]=cyc.length;H[cyc.length]=(H[cyc.length]??0)+1;}
  for(let d=1;d<=m;d++)if(m%d===0){let f=0;for(let [g,num] of Object.entries(H))if(d%g===0)f+=g*num;const j=m/d,v=p**(d-1)*(j%p?1:mon?0:p);if(f!==v)throw Error([p,m,mon,d,f,v]);checks++}
  stars+=Q;
 }
 return {stars,checks};
}
function catalog(p,n){
 const all=Array.from({length:n},(_,i)=>i),ee=[];
 for(let a=1;a<n;a++)for(let b=a+1;b<n;b++)ee.push([a,b]);
 const total=p**ee.length,dict=new Int32Array(total).fill(-1),rep=[],mod=a=>(a%p+p)%p;
 const norm=(A,l)=>{let j=0,k=1;for(let a=1;a<l.length;a++)for(let b=a+1;b<l.length;b++){
  const x=l[0],u=l[a],v=l[b];j+=k*mod(A[x*n+u]+A[u*n+v]-A[x*n+v]);k*=p;
 }return j};
 const dec=(r)=>{const A=new Int8Array(n*n);for(const [a,b] of ee){const d=r%p;r=Math.floor(r/p);A[a*n+b]=d;A[b*n+a]=-d;}return A};
 const trans=all.slice(1).map(i=>all.map(j=>j===i?i-1:j===i-1?i:j));
 for(let j=0;j<total;j++)if(dict[j]===-1){
   const k=rep.length;rep.push(j);const q=[j];dict[j]=k;
   for(const h of q){const A=dec(h);for(const l of trans){
    const w=norm(A,l);if(dict[w]===-1){dict[w]=k;q.push(w)}else if(dict[w]!==k)throw Error("orbit");
   }}
 }
 const cards=(j,m,out)=>{
  const A=dec(j),ans=new Int32Array(out.rep.length),L=[];
  function walk(t){if(L.length===m){ans[out.dict[norm(A,L)]]++;return}
   for(let i=t;i<=n-(m-L.length);i++){L.push(i);walk(i+1);L.pop()}}
  walk(0);return ans
 };
 return {rep,dict,cards}
}

function catFast(p,n){
 const ee=[],m=n-2;for(let a=1;a<n;a++)for(let b=a+1;b<n;b++)ee.push([a,b]);
 const total=p**ee.length,chunk=p===3?243:128,ps=ee.map((_,j)=>p**j),D=new Int32Array(total).fill(-1),rep=[];
 const idx=Array.from({length:n},()=>new Int16Array(n));ee.forEach(([a,b],j)=>{idx[a][b]=idx[b][a]=j});
 const T=[];for(let a=1;a<n-1;a++){
  const K=ee.map(([u,v],j)=>{let l=u===a?a+1:u===a+1?a:u, r=v===a?a+1:v===a+1?a:v;return [idx[l][r],l>r]});
  T.push(Array.from({length:Math.ceil(ee.length/(p===3?5:7))},(_,g)=>Int32Array.from({length:chunk},(_,x)=>{
   let y=0,k=0;while(x){let u=x%p;x=Math.floor(x/p);const w=g*(p===3?5:7)+k++;if(w<ee.length&&u){const [j,s]=K[w];y+=ps[j]*(s?p-u:u);}}return y;
  })))
 }
 const T0=[];const P=p**m,neg=new Int32Array(P);
 const Off=Array.from({length:P},(_,s)=>{let w=s,a=[];for(let i=0;i<m;i++){const x=w%p;w=Math.floor(w/p);a.push(x);neg[s]+=(x?(p-x):0)*p**i}
  let z=0,t=1;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){z+=((a[i]-a[j]+p)%p)*t;t*=p;}
  return z;
 });
 let ADD;if(p===3)ADD=Array.from({length:chunk},(_,x)=>Int16Array.from({length:chunk},(_,y)=>{let z=0,t=1;while(x||y){z+=((x+y)%3)*t;x=Math.floor(x/3);y=Math.floor(y/3);t*=3;} // row callback must not mutate its closed-over x
 return z;}));
 if(p===3)ADD=Array.from({length:chunk},(_,a)=>Int16Array.from({length:chunk},(_,b)=>{let x=a,y=b,z=0,t=1;while(x||y){z+=((x+y)%3)*t;x=Math.floor(x/3);y=Math.floor(y/3);t*=3;}return z;}));
 function flip0(v){let x=v%P,a=Off[x],b=Math.floor(v/P);if(p===2)return neg[x]+P*(a^b);
  return neg[x]+P*(ADD[a%chunk][b%chunk]+chunk*ADD[Math.floor(a/chunk)][Math.floor(b/chunk)]);
 }
 for(let j=0;j<total;j++)if(D[j]<0){
  let k=rep.length;rep.push(j);const Q=[j];D[j]=k;
  for(let v of Q){
   let y=flip0(v);if(D[y]<0){D[y]=k;Q.push(y)}else if(D[y]!==k)throw Error("zero flip");
   let a=v%chunk,b=Math.floor(v/chunk)%chunk,c=Math.floor(v/(chunk*chunk));
   for(let B of T){let u=B[0][a]+(B[1]?.[b]??0)+(B[2]?.[c]??0);if(D[u]<0){D[u]=k;Q.push(u)}else if(D[u]!==k)throw Error("permutation");}
  }
 }
 return {rep,dict:D}
}
function slim(p,n,rep,fast,cat){
 const C=Array.from({length:n},(_,m)=>cat(p,m)),edges=[];for(let a=1;a<n;a++)for(let b=a+1;b<n;b++)edges.push([a,b]);
 const mod=a=>(a%p+p)%p, B=rep.map(z=>{
  const A=new Int8Array(n*n);for(const [a,b] of edges){A[a*n+b]=z%p;A[b*n+a]=-A[a*n+b];z=Math.floor(z/p);}
  return C.map((X,m)=>{
   const ans=new Int16Array(X.rep.length),L=[];
   function rec(t){if(L.length===m){let a=0,d=1;for(let i=1;i<m;i++)for(let j=i+1;j<m;j++){const u=L[0],v=L[i],w=L[j];a+=d*mod(A[u*n+v]+A[v*n+w]-A[u*n+w]);d*=p;}
    ans[X.dict[a]]++;return;
   }for(let i=t;i<=n-m+L.length;i++){L.push(i);rec(i+1);L.pop();}}
   rec(0);return ans;
  });
 });
 const size=C.map(x=>x.rep.length);
 function valuations(bank,l,e=8){
  const M=l**e, mm=x=>(x%M+M)%M, inv=a=>{let x=0,y=1,b=M;while(a){let q=Math.floor(b/a);[b,a]=[a,b%a];[x,y]=[y,x-q*y]}return mm(x)};
  const rows=bank.reduce((a,d)=>a+size[n-d],0),cols=B.length;
  const A=Array.from({length:rows},()=>new Int32Array(cols));for(let j=0;j<cols;j++){let i=0;for(let d of bank)for(let c of B[j][n-d])A[i++][j]=c;}
  const ex=[],val=x=>{let t=0;while(x%l===0){t++;x/=l}return t};
  for(let k=0;k<rows&&k<cols;k++){
   let mi=-1,mj=-1,v=e;outer:for(let i=k;i<rows;i++)for(let j=k;j<cols;j++)if(A[i][j]){let w=val(A[i][j]);if(w<v){v=w;mi=i;mj=j;if(!v)break outer}}
   if(mi<0)break;ex.push(v);
   if(mi!==k)[A[k],A[mi]]=[A[mi],A[k]];
   if(mj!==k)for(let row of A)[row[k],row[mj]]=[row[mj],row[k]];
   const P=l**v,u=inv(A[k][k]/P);
   for(let i=k+1;i<rows;i++)if(A[i][k]){
    const c=mm(A[i][k]/P*u);for(let j=k+1;j<cols;j++)A[i][j]=mm(A[i][j]-c*A[k][j]);
   }
  }
  const out={};for(let v of ex)out[v]=(out[v]??0)+1;return out
 }
 const bank=Array.from({length:n},(_,k)=>k+1);
 return {size,n,total:rep.length,one:valuations([1],p),all:valuations(bank,p),small:valuations(p===2?[1,2,4]:[1,3],p),power:valuations(p===2?[1,2,4,8]:[1,3],p),omitted:bank.map(d=>valuations(bank.filter(f=>f!==d),p)),stage:bank.map((_,i)=>valuations(bank.slice(0,i+1),p)),depth:bank.map(d=>valuations([d],p))};
}
console.log(starReplay());
for(const [p,n] of [[2,8],[3,7]]){
 const r=slim(p,n,catFast(p,n).rep,catFast,catalog);
 if(p===2&&(r.total!==243||r.all[0]!==52||r.all[1]!==2||r.power[0]!==52||r.power[1]!==2||[0,1,3,7].map(i=>r.omitted[i][0]).join()!=="16,42,50,51"))throw Error("binary check");
 if(p===3&&(r.total!==3222||r.small[0]!==120||r.one[0]!==118||r.one[1]!==2))throw Error("ternary check");
 console.log(r);
}
```
