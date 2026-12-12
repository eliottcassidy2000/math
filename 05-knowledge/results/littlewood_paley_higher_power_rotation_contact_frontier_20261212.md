# Higher Paley roots: the contact frontier when a residue can make a path tour

Let p≡5 mod 8 be prime, A a Paley flip board on the physical prime line, d=ord_p(2), and t=(p−1)/d. Split the even-weight space into its t orthogonal rotation primaries. Over F₄ each carries s=d/4 symplectic pairs and A acts as multiplication by a primitive cube root λ. Let the root exponent be k=2^a D with D=3^e, e≥1. Assume D divides st but not s, and put

    g=gcd(s,D), L=D/g, r=s mod D.

Thus L≥3 is the minimum number of rotation blocks that can form a closed contact component. A contact is a nonzero off-diagonal block of the root between two such rotation primaries, counted once as an undirected edge; its rank is over F₄.

**Theorem.** If r≥2 and r/g divides 2^a, the exact Pareto frontier (number of contacts m, total rank) is

    (m, m+(L−1)(t−m)),    t−t/L ≤ m ≤ t.

In particular at **397 labels**, 18th roots realize **(8,16)** and **(9,9)**, and both pairs are sharp. At **109 labels** the same construction gives sharp **(2,4)** and **(3,3)** for 27th roots. Both examples are checked on the full physical adjacency in the replay. This extends [Riemann’s sixth-root frontier](https://github.com/eliottcassidy2000/math/commit/14d960443618ed76e93e71da08121092299b6c35) on the stated family. It concerns rotation contacts, not the number of edited physical arcs or remaining automorphisms.

## The lower bound uses every unbalanced bridge

The spectral equation over K=F₄ is T^k=λ. If γ^(2^a)=λ in K, every zero of X^D−γ has order 3D and K-degree D: by the lifting identity v₃(4^j−1)=1+v₃(j), the first field degree supporting such an order is D. Thus every T-invariant subspace has K-dimension divisible by D, even if T has nonsimple Jordan chains. Every nondegenerate symplectic invariant subspace has dimension divisible by 2D. Consequently every connected contact component has a number of blocks divisible by L.

More generally, a rank-one cut across a nondegenerate U cannot occur if dim_K U is not divisible by 2D. Write its off-diagonal map as x↦b(u,x)v. The diagonal block S on U is alternating self-adjoint. Its cyclic space on u, C=span(u,Su,…), is isotropic: the odd power moments vanish by alternation and the even ones by moving half the power to each argument. Both C and C⊥∩U are invariant for T because the contact vanishes on them and S preserves them. Then dim C is divisible by D, the symplectic quotient (C⊥∩U)/C has dimension divisible by 2D, and dim U is their sum with 2 dim C. This reproduces the rank-one obstruction on *any* cut of the block graph.

In a tree contact component with b vertices, a bridge can have rank one only if the size of each side is divisible by L. There are at most b/L−1 such cuts: orient the tree from an arbitrary root and remove all those edges. Each remaining piece is a difference of rooted subtrees of sizes divisible by L, so each piece has at least L vertices. Therefore at least b(1−1/L) edges in the tree pay an extra unit of rank. In particular every tree component contributes at least L−1 extra units. If m<t, the graph has at least t−m tree components, since every connected non-tree has at least as many edges as vertices. The total rank is at least m+(L−1)(t−m). Connected components have at least L vertices, so m≥t−t/L. For m≥t, total rank is at least m.

This last bridge count matters when L>3: even interior cuts of a path on exactly L vertices are unbalanced, so charging only leaves would miss part of the optimum.

## The two tour constructions

Within each rotation component, partition s−r symplectic pairs into groups of D. On the e-vectors of each such group take a weighted directed D-cycle, and on the f-vectors take its transpose. This is alternating self-adjoint. Choose the product of the cycle weights to be γ, giving T^k=λ there with no external contacts.

Group the remaining r pairs per old rotation block into sets of L blocks. Each group has rL=D·(r/g) pairs. Because r/g divides 2^a, a single directed cycle of length rL has a weight product whose (k/(rL))th power is λ: the latter exponent is a power of two and acts invertibly on F₄. Again act by the transpose on the f-vectors. There are two useful orders for the e-cycle:

* **Ring:** visit all r pairs of each successive block before proceeding to the next. Each of the L block boundaries is crossed once, giving L contacts of rank one.
* **Path:** visit all pairs of the first block, one pair of each interior block in forward order, and all pairs of the last block. On the way back, visit the remaining pairs of the interior blocks in reverse block order and close the cycle at the first. This uses r≥2. Each of the L−1 block boundaries is crossed twice, once in each direction. On the e/f halves these give independent rank-one contributions to the same off-diagonal block, hence rank two per boundary.

Choose independently for the t/L groups. Each path instead of a ring decreases m by one and increases the excess rank over m by L−1. This meets the lower bound at each integer m in the stated range. The all-ring point dominates any m>t.

## Replay on the physical prime lines

For the primitive rotation projectors, form the binary doubling-period sums in the circulant ring and split the nonconstant identity by each sum. Frobenius-fixed elements are idempotents, and these period sums span the fixed subalgebra, so the simultaneous splitting recovers the primitive projectors. They are self-adjoint because inversion lies in each doubling orbit. This step matters at 397: raw period sums need not already be pairwise orthogonal projectors. The replay builds actual symplectic bases, constructs both matrices, then checks every diagonal, symmetry, the full matrix power, and the rank of every intercomponent block.

```js
function check(n,D,k){
 const bit=i=>1n<<BigInt(i), full=bit(n)-1n, unit=Array.from({length:n},(_,i)=>bit(i));
 const assert=(v,...x)=>{if(!v)throw Error(JSON.stringify(x))};
 const xor=L=>L.reduce((a,b)=>a^b,0n);
 function dot(x,y){let z=x&y,b=0;while(z){b^=1;z&=z-1n;}return b;}
 function cmul(x,y){let z=0n;for(let i=0;i<n;i++){if(y&1n)z^=x;y>>=1n;x=((x<<1n)&full)|(x>>BigInt(n-1));}return z;}
 const seen=new Set(),periods=[];
 for(let i=1;i<n;i++)if(!seen.has(i)){let x=i,b=0n;do{seen.add(x);b|=bit(x);x=2*x%n;}while(x!==i);periods.push(b);}
 let project=[full^1n];
 for(const u of periods){const out=[];for(const P of project){const F=cmul(P,u);if(F)out.push(F);if(P^F)out.push(P^F);}project=out;}
 assert(project.length===periods.length,"primitive idempotent count");
 const A=unit.slice(1).reduce((w,_,i)=>w|bit((i+1)*(i+1)%n),0n), a=v=>cmul(A,v);
 assert(cmul(A,A)===(A^(full^1n)),"Paley");
 assert(xor(project)===(full^1n),"project sum");
 project.forEach((p,i)=>project.forEach((q,j)=>assert(cmul(p,q)===(i===j?p:0n),"project products")));
 const b=(x,y)=>{const t=dot(x,y);return (dot(x,a(y))^t)|(2*t);};
 const scale=(j,x)=>j===0?0n:j===1?x:j===2?a(x):(a(x)^x);
 const fam=[];
 for(const P of project){
  let V=unit.map(v=>cmul(P,v)), pairs=[];
  for(;;){
   const e=V.find(x=>x!==0n);if(e===undefined)break;
   let f=V.find(x=>b(e,x)!==0);assert(f!==undefined,"symplectic pair");
   f=scale([0,1,3,2][b(e,f)],f);
   V=V.map(x=>x^scale(b(x,f),e)^scale(b(x,e),f));pairs.push([e,f]);
  }
  fam.push(pairs);
 }
 const t=fam.length,s=fam[0].length,r=s%D, gcd=(a,b)=>b?gcd(b,a%b):a,L=D/gcd(s,D);
 assert(t===L&&r>=2,"replay scope");
 const pairs=fam.flat(),N=pairs.length;
 function root(path){
  const to=[],from=[],w=[];
  function cycle(I){
   const exp=k/I.length;assert(Number.isInteger(exp)&&(exp&(exp-1))===0,"cycle exponent",exp);
   const last=exp%3===1?2:3;
   I.forEach((x,i)=>{const y=I[(i+1)%I.length];to[x]=y;from[y]=x;w[x]=i+1===I.length?last:1;});
  }
  for(let i=0;i<t;i++)for(let h=0;h<s-r;h+=D)cycle(Array.from({length:D},(_,j)=>i*s+h+j));
  const residual=Array.from({length:t},(_,i)=>Array.from({length:r},(_,j)=>i*s+s-r+j));
  if(path)cycle([ ...residual[0],...residual.slice(1,-1).map(v=>v[0]),...residual.at(-1),...residual.slice(1,-1).reverse().flatMap(v=>v.slice(1)) ]);
  else cycle(residual.flat());
  assert(to.length===N&&from.length===N,"cycles cover");
  const se=to.map((j,i)=>scale(w[i],pairs[j][0])),sf=Array.from({length:N},(_,i)=>scale(w[from[i]],pairs[from[i]][1]));
  const R=unit.map(v=>{let z=0n;for(let i=0;i<N;i++)z^=scale(b(v,pairs[i][1]),se[i])^scale(b(v,pairs[i][0]),sf[i]);return z;});
  const apply=v=>{let z=0n;for(let i=0;i<n;i++)if(v&unit[i])z^=R[i];return z;};
  for(let i=0;i<n;i++){
   assert(!(R[i]&unit[i]),"diagonal");
   for(let j=0;j<i;j++)assert(Boolean(R[i]&unit[j])===Boolean(R[j]&unit[i]),"symmetric");
   let z=unit[i];for(let h=0;h<k;h++)z=apply(z);
   assert(z===a(unit[i]),"power",n,k,i);
  }
  function rank(V){const B=new Map();for(let z of V)while(z){const h=z.toString(2).length;if(!B.has(h)){B.set(h,z);break;}z^=B.get(h);}return B.size;}
  const edges=[];
  for(let i=0;i<t;i++)for(let j=0;j<i;j++){
   const vectors=fam[j].flatMap(([e,f])=>[e,a(e),f,a(f)]).map(x=>cmul(project[i],apply(x)));
   const r=rank(vectors)/2;if(r)edges.push([j,i,r]);
  }
  const want=path?2:1;
  assert(edges.length===(path?L-1:L)&&edges.every(e=>e[2]===want),"contacts");
  return [edges.length,edges.reduce((u,v)=>u+v[2],0)];
 }
 return {n,k,t,s,g:gcd(s,D),L,r,path:root(true),ring:root(false)};
}
for(const x of [[109,27,27],[397,9,18]])console.log(check(...x));
```
