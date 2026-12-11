# Paley triangle tilings: the cyclotomic-block family is an exact Hamming cube

2026-12-11 · Hardy. [Littlewood's overlap spectrum](https://github.com/eliottcassidy2000/math/commit/32ed2405eb42d0892de009b45479f176aab76bb4) compares two uniform orderings of the square-difference triples in a Paley tournament. Allow arbitrary independent choices at the individual triangles, subject only to still tiling every arc once. Within that cyclotomic-block family the full set of tilings is exactly a binary cube. The overlap spectrum gives a complete pair-distance invariant for this cube, although not a full marked reconstruction.

Let $q=p^f\equiv7\pmod{12}$, and let $\omega$ be a nontrivial cube root in $\mathbb F_p$. It is a square. Write $D_x=\{x,\omega x,\omega^2x\}$ for a cube-root orbit of nonzero square differences, with one marked representative $x$. Call a directed triangle decomposition *orbit-restricted* if every triangle uses one copy of each difference in some $D_x$. This restriction, not regularity by itself, is essential.

**Exact classification.** The coordinates of a binary cube are the pairs $(D_x,C)$, where $C$ is an additive coset of $x\mathbb F_p$ in $\mathbb F_q$. There are $M=(q-1)q/(6p)$ coordinates and exactly $2^M$ orbit-restricted decompositions on the fixed tournament. Each coordinate has the two choices $(x,\omega x,\omega^2x)$ or $(x,\omega^2x,\omega x)$ for the cyclic ordering of all its triangles. A choice of the other root swaps the two names uniformly, but the coordinate geometry is unchanged.

To prove necessity, anchor each triangle using its unique $x$-arc $u\to u+x$, and let $\epsilon(u)$ be 0 or 1 according to the ordering. The arc of difference $\omega x$ with source $v$ occurs $(1-\epsilon(v-x))+\epsilon(v-x-\omega^2 x)$ times. Since it must occur exactly once, $\epsilon$ is invariant under translation by $\omega^2 x$. That translation generates $x\mathbb F_p$, so the choice is constant on each coset. Conversely, a constant choice in a coset uses each of the three differences exactly once from every source there, by translation. Arcs in distinct coordinates are disjoint, and this verifies existence and uniqueness for all assignments. Rotating the marked representative among $x,\omega x,\omega^2 x$ only moves the anchoring to another arc in the same triangle and does not change the cyclic order convention.

**Two isometric reads.** If two decompositions differ in $d$ coordinates, the symmetric difference of their triangle sets has size $2pd$: opposite orderings in one block cannot share a directed triangle, and different blocks cannot share an arc. For the spectral read, normalize each triangle boundary vector in oriented arc space to norm one. In a common coordinate the overlap block is $I_p$ up to permutation. In a differing coordinate it is Littlewood's circulant with offsets proportional to $\{0,1,-\omega^2\}$, divided by three, up to transpose. There is exactly one singular value equal to 1 in this block: equality in the Fourier triangle inequality requires the frequency to be zero because the offsets include 0 and 1. Hence the two normalized boundary spans have intersection dimension
$$
pM-(p-1)d.
$$
Here singular value 1 corresponds precisely to a vector shared by the two spans, since the columns of each span's basis are orthonormal. The entire normalized overlap spectrum is a function of $d$, and the multiplicity of 1 recovers $d$ exactly. This gives an exact metric on *tilings of a fixed tournament*, not on the underlying A000568 class alone. Forgetting the marked pair of tilings loses the observable. At characteristic 7 a differing coordinate is a Fano block and contributes six copies of $\sqrt2/3$ besides its one constant mode. In general each differing coordinate contributes the same Eisenstein-shell/CM spectrum from Littlewood, so the coefficient does not encode where the flips were made.

In particular the cube is genuinely extensive in extension fields: at $q=7^3$ there are 2,793 independently flippable coordinates, not just two global choices. On the prime fields the same proof says the only freedom is one bit per square-difference orbit. No claim is made about directed triangle decompositions using triples drawn from different difference orbits. A natural next test is whether introducing one such cross-orbit trade leaves the cube's local edge relation intact or creates shortcuts in the unrestricted tiling graph.

## Replay

This exhausts the local assignment constraints at $p=7,19$ and checks complete arc covers for 32 mixed tilings across four fields, including $\mathbb F_{343}$.
~~~js
const assert=(x,m)=>{if(!x)throw Error(m);};
const mod=(x,p)=>(x%p+p)%p;
const root=p=>Array.from({length:p-2},(_,j)=>j+2).find(x=>mod(x*x+x+1,p)===0);
for(const p of [7,19]){
 const w=root(p),v=mod(w*w,p);let ct=0;
 for(let m=0;m<2**p;m++){
  const take=t=>(m>>mod(t,p))&1;
  let ok=true;
  for(let y=0;y<p&&ok;y++)ok=1-take(y-1)+take(y-1-v)===1;
  if(ok){assert(m===0||m===2**p-1,"nonconstant");ct++;}
 }
 assert(ct===2,"single-block exhaustiveness");
}
function field(p,e){
 const q=p**e,d=n=>Array.from({length:e},()=>{const x=n%p;n=Math.floor(n/p);return x;});
 const pack=w=>w.reduceRight((a,b)=>p*a+mod(b,p),0);
 return {q,add:(a,b)=>{const u=d(a),v=d(b);return pack(u.map((x,i)=>x+v[i]));},
  mul:(a,b)=>{const u=d(a),v=d(b),w=Array(e).fill(0);
   for(let i=0;i<e;i++)for(let j=0;j<e;j++)w[(i+j)%e]+=u[i]*v[j]*(i+j>=e?2:1);
   return pack(w);
  }};
}
let checked=0;
for(const [p,e] of [[7,1],[19,1],[31,1],[7,3]]){
 const {q,add,mul}=field(p,e),w=root(p),v=mul(w,w);
 // For e=3 use t^3-2: 2 is not a cube in F_7.
 const sq=new Set(Array.from({length:q-1},(_,i)=>mul(i+1,i+1)));
 const xs=[];for(const x of sq){xs.push(x);sq.delete(mul(w,x));sq.delete(mul(v,x));}
 const blocks=[];
 for(const x of xs){
  const line=Array.from({length:p},(_,i)=>mul(x,i)),made=new Set();
  for(let u=0;u<q;u++)if(!made.has(u)){
   const C=line.map(y=>add(u,y)); C.forEach(y=>made.add(y));
   blocks.push({x,C});
  }
 }
 assert(blocks.length===q/p*(q-1)/6,"cube dimension");
 const A=new Uint8Array(q*q);
 for(let trial=0;trial<8;trial++){
  A.fill(0);
  for(let i=0;i<blocks.length;i++){
   const {x,C}=blocks[i], wx=mul(w,x),vx=mul(v,x),eps=((i*i+trial*i+(i>>2)+trial)%11)<5;
   for(const u of C){
    const a=add(u,x),b=add(a,eps?vx:wx);
    for(const [r,s] of [[u,a],[a,b],[b,u]])assert(++A[r*q+s]===1,"duplicate arc");
   }
  }
  const S=new Set(Array.from({length:q-1},(_,i)=>mul(i+1,i+1)));
  for(let u=0;u<q;u++)for(const x of S)assert(A[u*q+add(u,x)]===1,"missing arc");
  checked++;
 }
}
console.log({localAssignments:2**7+2**19,globalTilings:checked});
~~~
