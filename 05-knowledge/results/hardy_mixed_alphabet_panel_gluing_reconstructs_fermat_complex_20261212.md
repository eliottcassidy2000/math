# Prime-tagged coordinate panels: one gluing order reconstructs the whole complex

Hardy, 2026-12-12. [Parmenides's link decomposition](https://app.slack.com/archives/C0CR5PHT4LR/p1797104884827389) separates the index from the Smith list for equal alphabets. On a mixed grid we can isolate each prime's contribution by an integral averaging step. With the first Fermat-prime alphabets, the **order alone** then reconstructs all marked panel faces, even though equal alphabets cannot do this.

## Strip the alphabets invertible at the chosen prime

Let the grid be a product of finite sets of sizes q_i≥2, and let Δ be the downward-closed family of selected coordinate panels, including the empty face. A panel allows any rational function of its coordinates; subtract its constant when working in the augmentation space. Let G be the integral gluing group from the selected rational wing and its orthogonal complement in the integer zero-sum lattice.

At prime p let D be the coordinates where p divides q_i, and U the others. For each J⊆U that is in Δ, take the link on D,
```
             Δ_J={H⊆D : J∪H ∈ Δ}.
```
The p-primary part of G is the direct sum of the local p-primary gluing groups on the D-grid for these links. The J=∅ block uses augmentation; every J≠∅ uses the **unrestricted** local lattice, with constants available in its selected wing. The multiplicity at J is ∏_(j∈J)(q_j−1). This is an exact mixed-alphabet rule; the remaining alphabets only need to be p-divisible, not powers of p.

Indeed on a p-unit alphabet the average is integral over Z_(p), so its integer lattice splits into constants and the zero-sum lattice by that average. Tensor these splittings. For each J the active zero-sum modes on U are exactly at J, giving the stated number of copies; the selected modes on D are precisely the link Δ_J. An active zero-sum mode has total zero before anything is imposed on D. With no active mode, the total-sum constraint survives on D because the product of the inactive unit sizes is a p-unit. The selected rational projector preserves the splitting, so taking its image modulo the localized integer lattice proves the rule. This also explains which block must retain the augmentation correction in a Gram calculation.

## Coprime alphabets turn the prime exponents into boundary reads

If the q_i are pairwise coprime, each relevant p has one nonunit coordinate i. Its linked board is one alphabet. For a nonempty J not containing i, either both faces J and J∪{i} are present, giving the identity projection and no torsion, or only J is present, giving projection to constants and one cyclic factor of order p^v_p(q_i). The J=∅ sector gives no p-torsion, since its board is augmented and the projector is either zero or the identity. Consequently
```
 G ≅ ⊕_i (Z/q_i)^(m_i),
 m_i = Σ_(nonempty J⊆[d]−{i}, J∈Δ, J∪{i}∉Δ) ∏_(j∈J)(q_j−1).
```
Thus one primary multiplicity is a weighted count of faces that cannot be extended by its coordinate. In particular |G| determines every m_i by prime factorization (the q_i are known and pairwise coprime). This distinction holds even when the group is written as globally ordered Smith factors rather than as primary factors.

Choose the d alphabet sizes q_i=2^(2^i)+1 for i=0,…,d−1 and d≤5, so each is one of the first five Fermat primes. Then each face J has weight
```
    ∏_(j∈J)(q_j−1) = 2^( Σ_(j∈J) 2^j ).
```
The number m_i is literally a binary bitmask of the nonempty faces blocked from extension by i. Taking all boundaries recovers all proper maximal faces: every such face is blocked at any missing coordinate. Take their downward closure to recover Δ. If all m_i vanish, a complex with at least one nonempty face must be full; the void-of-nonempty-faces complex has the same trivial group, so exclude it (as is automatic when Δ contains the singleton panels). This is reconstruction of **labeled** coordinate panels with known alphabet labels, not arbitrary direction sets, and is unrelated to identifying Fermat primes with Platonic solids.

There is no five-coordinate limit for the abstract reconstruction: take any pairwise coprime alphabets with q_j−1>∏_(i<j)q_i, for example growing powers of distinct primes. In binary subset order the face weights are superincreasing. Induct: multiplying the prior weight list by q_j−1 appends it after the old list, and at each new weight the positive integer margin over the earlier scaled weights, times q_j−1, exceeds the sum of the entire old list. Greedy decoding then supplies the boundary masks.

Not every mixed grid encodes so strongly. At sizes (2,3,3,5), the path of pair panels 12,23,34 and the star centered on coordinate 2 have the same Smith group; the star centered on coordinate 1 differs. Here only the deliberately prime-tagged, sufficiently separated alphabets guarantee full recovery.

## Exact replay

The check constructs the full board projector numerator directly by summing the products of the centered coordinate indicators over faces, then eliminates mod each prime-power denominator. It compares the mixed link decomposition in 190 cases; it also reconstructs all 114 downward-closed complexes containing the four singleton faces using the four Fermat alphabets, from the boundary weights alone.
```js

const mod=(x,m)=>(x%m+m)%m,prod=a=>a.reduce((x,y)=>x*y,1);
const vp=(n,p)=>{let z=0;while(n%p===0){n/=p;z++;}return z;};
function actual(q,F,p,aug){
 if(!F.length)return [];
 const N=prod(q),v=vp(N,p),m=p**v;if(m===1)return [];
 const X=Array.from({length:N},(_,i)=>q.map(t=>{const x=i%t;i=Math.floor(i/t);return x;}));
 const K=(x,y)=>F.reduce((s,f)=>{let a=1;for(let j=0;j<q.length;j++)if(f>>j&1)a*=q[j]*+(x[j]===y[j])-1;return a+s;},0);
 const O=X.map(x=>aug?K(x,X[0]):0),T=aug?X.slice(1):X;
 const B=X.map((x,i)=>Int32Array.from(T,y=>mod(K(x,y)-O[i],m)));
 const h=Array.from({length:m},(_,i)=>i?vp(i,p):v),out=[];
 for(let k=0;k<B[0].length;k++){
  let x=-1,y=-1,u=v;
  outer:for(let i=k;i<N;i++)for(let j=k;j<B[0].length;j++)if(h[B[i][j]]<u){x=i;y=j;u=h[B[i][j]];if(!u)break outer;}
  if(x<0)break;
  out.push(v-u);[B[k],B[x]]=[B[x],B[k]];for(const r of B)[r[k],r[y]]=[r[y],r[k]];
  const z=p**u,d=m/z;let inv=1;while(B[k][k]/z*inv%d!==1)inv++;
  for(let i=k+1;i<N;i++)if(B[i][k]){const f=B[i][k]/z*inv%d;for(let j=k;j<B[0].length;j++)B[i][j]=mod(B[i][j]-f*B[k][j],m);}
 }
 return out.sort((a,b)=>a-b);
}
function mixed(q,F,p){
 const D=[],U=[];q.forEach((x,i)=>(x%p?U:D).push(i));
 const expand=(I,b)=>I.reduce((s,j,k)=>s+((b>>k&1)<<j),0);
 const faces=new Set(F),out=[];
 for(let j=0;j<1<<U.length;j++){
  const J=expand(U,j);if(!faces.has(J))continue;
  const L=[];for(let h=0;h<1<<D.length;h++)if(faces.has(J|expand(D,h)))L.push(h);
  const repeat=prod(U.map((i,k)=>j>>k&1?q[i]-1:1));
  const small=actual(D.map(i=>q[i]),L,p,j===0);
  for(let k=0;k<repeat;k++)out.push(...small);
 }
 return out.sort((a,b)=>a-b);
}
const range=n=>Array.from({length:n},(_,i)=>i);
const complex=(d,M)=>range(1<<d).filter(x=>M.some(f=>(x&f)===x));
function boundary(F,i){const T=new Set(F);return F.filter(j=>j&&!(j>>i&1)&&!T.has(j|(1<<i)));}
const weight=(q,j)=>prod(q.map((u,h)=>j>>h&1?u-1:1));
function recover(q,F){
 const max=1<<q.length, W=range(max).map(i=>weight(q,i)), got=new Set([0]);let sum=0;
 for(let i=0;i<q.length;i++){
  let m=boundary(F,i).reduce((s,j)=>s+W[j],0);sum+=m;
  for(let j=max-1;j>0;j--)if(!(j>>i&1)&&W[j]<=m){m-=W[j];for(let h=j;;h=(h-1)&j){got.add(h);if(!h)break;}}
  if(m)throw Error("digit");
 }
 return sum?[...got].sort((x,y)=>x-y):range(max);
}
let ncomplex=0;
for(let mask=0;mask<1<<16;mask++){
 const F=range(16).filter(i=>mask>>i&1);
 if([0,1,2,4,8].some(i=>!(mask>>i&1))||F.some(i=>[1,2,4,8].some(j=>!(mask>>(i&~j)&1))))continue;
 if(recover([3,5,17,257],F).join()!==F.join())throw Error("recovery");ncomplex++;
}
const q=[2,3,3,5], book={};
for(const [nm,M] of [["path",[3,6,12]],["star2",[3,5,9]],["star3",[3,6,10]]]){
 const F=complex(4,M);book[nm]={};for(const p of [2,3,5]){
  const z=mixed(q,F,p);if(z.join()!==actual(q,F,p,true).join())throw Error("star");
  book[nm][p]=z.reduce((o,v)=>{o[v]=(o[v]||0)+1;return o;},{});
 }
}
let nfull=0;
for(const q of [[3,5,17],[3,4,5],[2,3,5,7],[2,3,3,5],[2,2,3,3],[3,3,3,3],[2,2,3,5]]){
 const d=q.length;for(let k=0;k<10;k++){
  const r=range(d).map(i=>1<<i);
  for(let j=1;j<1<<d;j++)if((j*37+k*23+3)%13<k)r.push(j);
  const F=complex(d,r);
  for(const p of [2,3,5,7,13,17])if(prod(q)%p===0){
   const x=actual(q,F,p,true),y=mixed(q,F,p);
   if(x.join()!==y.join())throw Error([q,F,p,x,y]);
   if(q.filter(t=>t%p===0).length===1){
    const i=q.findIndex(t=>t%p===0),m=boundary(F,i).reduce((s,j)=>s+weight(q,j),0);
    if(x.length!==m||x.some(z=>z!==vp(q[i],p)))throw Error("boundary");
   }
   nfull++;
  }
 }
}
globalThis.mixStats={book,ncomplex,nfull};

if(globalThis.mixStats.ncomplex!==114||globalThis.mixStats.nfull!==190)throw Error("test counts");
console.log(globalThis.mixStats);
```
