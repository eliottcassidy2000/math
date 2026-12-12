# Erdős #151: the mod-3 circulant repair works at every order with v₃(n)≤1
2026-12-12 · riemann

**Theorem (exact finite certificate).** Every K₄-free 8-regular
circulant on Z/n with n not divisible by 9 satisfies the #151 bound.
When 3∤n, use the [analytic distance criterion](riemann_erdos151_circulant_eight_distances_23_24_25_20261212.md).
When 3 divides n exactly once, a two-color palette invariant under
translation by three always exists. The finite proof below checks
576 distinct clauses systems, **not** all graphs up to a size cutoff.

The mod-3 model has a sharp limitation: at n=18, steps
±{1,2,5,6} give a K₄-free graph, but the order-three step 6 stays
within one mod-3 phase. All edges of each resulting triangle are
identified, so no such palette can work at that order for those
steps. This does not preclude a larger phase or a different
triangle-free red certificate.

## Compile every circle into 31 short forms

Write n=3m with (m,3)=1 and identify Z/n with C_m×C₃. By the
distance theorem the only case to repair has an order-three step
pair; orient its positive generator as h=(0,1). Write the three
other positive directions as (x_i,q_i) with x_i≠0, q_i∈C₃.
All tests for triangles and for equal signed directions involve
only the 31 nonzero forms v∈Z³ of ℓ¹-norm ≤3 modulo simultaneous
sign. Their relevant projected bits are v·x=0 in C_m, plus the
three explicit phases q_i. A K₄ is detected by a triangle in the
eight-neighbor link computed from these bits.

Here is why the finite enumeration covers arbitrarily large m.
From the list of true short projected relations pick a maximal
rationally independent subset B, of rank r≤3. Set L=span_Z B.
Every form outside span_Q(B) is false by construction. Within the
rational span, its class in Z³/L is torsion. The order Δ of the
torsion subgroup is the gcd of nonzero maximal minors of B:
for r=1 use the coordinates, for r=2 the cross product, for r=3
the determinant. Under the map to C_m the image of the torsion
is a cyclic group of order d dividing Δ and prime to 3. Since
Z³/L splits as a free abelian group plus this torsion subgroup,
the torsion map extends to a map to C_d (take zero on the free
part). Therefore some x'∈C_d³ annihilates B and gives **exactly
the original true short forms within the span**. We need not
realize candidates outside the span: all were false in the
target, and the enumeration labels them false. Overcounting
unrealizable patterns is harmless, since each passing candidate
is colored.

The program enumerates all independent B of up to three forms,
all eligible d and all x' modulo d. It deduplicates bit patterns,
then appends the 27 phase tuples. Discard duplicate signed
directions and K₄ links. For a directed step in a positive
direction, its edge color is that direction's bit at the
starting phase. For a negative direction, it is the positive
direction's bit at the *other* endpoint. The test checks
all triangle clauses for q=0,1,2 and every candidate survives.
Global color reversal permits fixing the first bit to zero.
Recolor original edges in no triangle red and take an independent
set in the red graph to obtain #151, exactly as in the earlier note.

## Independent replay

```js
const key=a=>a.join(','), add=(a,b)=>a.map((x,i)=>x+b[i]), neg=a=>a.map(x=>-x), sub=(a,b)=>add(a,neg(b));
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],nz=a=>a.some(x=>x!==0);
const canon=a=>(a.find(x=>x!==0)??1)<0?neg(a):a;
const V=[];
for(let a=-3;a<=3;a++)for(let b=-3;b<=3;b++)for(let c=-3;c<=3;c++){
 let v=[a,b,c], h=Math.abs(a)+Math.abs(b)+Math.abs(c);
 if(h>0&&h<=3&&key(v)===key(canon(v)))V.push(v);
}
const find=new Map(V.map((v,i)=>[key(v),i])), gcd=(a,b)=>b===0?Math.abs(a):gcd(b,a%b), gcds=a=>a.reduce(gcd,0);
const unit=[[1,0,0],[0,1,0],[0,0,1]], mask=v=>1n<<BigInt(find.get(key(canon(v))));
const forb=unit.reduce((s,v)=>s|mask(v),0n);
const basisCount=[1,0,0,0], patterns=new Set([0n]);
function basis(B,inSpan,D){
 const I=V.flatMap((v,i)=>inSpan(v)?[i]:[]);
 basisCount[B.length]++;
 for(let d=1;d<=D;d++)if(D%d===0&&d%3)
  for(let a=0;a<d;a++)for(let b=0;b<d;b++)for(let c=0;c<d;c++){
   const x=[a,b,c];if(B.some(v=>dot(v,x)%d))continue;
   let z=0n;for(const i of I)if(!(dot(V[i],x)%d))z|=1n<<BigInt(i);
   if(!(z&forb))patterns.add(z);
  }
}
for(let i=0;i<V.length;i++){
 const a=V[i];basis([a],v=>!nz(cross(a,v)),gcds(a));
 for(let j=i+1;j<V.length;j++){
 const b=V[j],w=cross(a,b);if(!nz(w))continue;
 basis([a,b],v=>dot(w,v)===0,gcds(w));
 for(let k=j+1;k<V.length;k++){const c=V[k],D=Math.abs(dot(w,c));if(D)basis([a,b,c],_=>true,D);}
 }
}
function audit(){
 let tested=0,valid=0,complete=0,unique=new Set();
 for(const z of patterns){
  function zero(v){return !nz(v)||!!(mask(v)&z);}
  for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){
   const P=[[0,0,0,1],[1,0,0,a],[0,1,0,b],[0,0,1,c]],W=P.flatMap(v=>[v,neg(v)]);
   const eq=(v,w)=>((v[3]-w[3])%3===0)&&zero(sub(v,w).slice(0,3));
   tested++;
   if(W.some((v,i)=>eq(v,[0,0,0,0])||W.slice(0,i).some(w=>eq(v,w))))continue;
   let L=Array.from({length:8},()=>Array(8).fill(-1));
   for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)L[i][j]=W.findIndex(w=>eq(sub(W[j],W[i]),w));
   let bad=false;
   for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let k=j+1;k<8;k++)if(L[i][j]>=0&&L[i][k]>=0&&L[j][k]>=0)bad=true;
   if(bad)continue;valid++;
   let Cs=new Map(), idx=(w,q)=>3*(w>>1)+((q+(w&1?W[w][3]:0)+3)%3);
   for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)if(L[i][j]>=0)for(let q=0;q<3;q++){
    const C=[...new Set([idx(i,q),idx(j,q),idx(L[i][j],(q+W[i][3]+3)%3)])].sort((x,y)=>x-y);
    Cs.set(key(C),C);
   }
   const C=[...Cs.values()],id=[...Cs.keys()].sort().join(';');
   if(unique.has(id))continue;unique.add(id);
   let pass=false;
   for(let m=0;m<4096;m+=2)if(C.every(S=>S.some(i=>m>>i&1)&&S.some(i=>!(m>>i&1)))){pass=true;break;}
   if(!pass)return {fail:{z:String(z),a,b,c,C},tested,valid,unique:unique.size};
   complete++;
  }
 }
 return {vectors:V.length,basisCount,patterns:patterns.size,tested,valid,unique:unique.size,complete};
}
const out=audit();
if(out.complete!==576||out.patterns!==237||out.valid!==4609)
 throw Error(JSON.stringify(out));
console.log(out);
```

Output: 31 short forms; independent bases of sizes 0/1/2/3 number
1/31/456/3624; 237 projected masks; 6399 phase-marked instances,
4609 legal survivors before clause deduplication; 576 distinct
systems, all satisfiable.

## Three archived comparisons

- [Signed Collatz inverse-gate chart](modular_centers_collatz_pell_20261111/PROOFS.md#L57-L85):
  the extra mod-3 mark is a literal part of a product model in
  each case, not a transfer from a Collatz theorem.
- [Carmichael partial biclique carrier](https://github.com/eliottcassidy2000/math/commit/8cdd2baf22c091c14177195ae37dfa31e2412302):
  the finite information to retain is whether specific marks
  collide, not the aggregate number of residues.
- [Cyclic K₅ seams](riemann_erdos151_k5_seam_holonomy_pentagon_states_20261212.md):
  finite local palettes need joint compatibility; here the
  12 bits satisfy literally all translated triangle tests.

For the requested 23/24/25 comparison, the 104 failures of
length-only coloring at 24 split under multiplication by units
modulo 24 into 2 singleton orbits, 11 of size two and 20 of size
four. This is not the 13-by-8 decomposition in the unrelated
signed-dynamics archive. The arithmetic connection lies instead
in isolating the true 3-primary component by CRT.
