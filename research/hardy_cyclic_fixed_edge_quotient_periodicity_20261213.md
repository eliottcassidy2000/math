# The factor of seven is forced by the fixed-edge action

The [upper Chan–Pak flag at p=9,960,169](https://github.com/eliottcassidy2000/math/blob/263af8c773760b3c49d84398732faa5ce0b46826/research/chan_pak_9960169_first_sixteen_core_topology_20261213.md) has an order-seven rotation with fixed set exactly an edge. Euler's [integral computation](https://github.com/eliottcassidy2000/math/blob/1d1b3f19bc4c09681ce6eeccbec5e399ee3ad24e/research/chan-pak-sixteen-core-integral-homotopy.md) gives reduced homology Z in degrees 3 and 4 only. Hadamard, Shannon and others independently computed the quotient degrees (1,7). Here is a uniform explanation: the degrees are forced by those two homology groups and the fixed set; the particular tournament arcs are not needed once these hypotheses are checked.

## Two-row quotient lemma

Let C_l for an odd prime l act without cell inversions on a finite cellular complex X, with nonempty contractible fixed subcomplex A and free orbits of all cells not in A. Assume the only nonzero reduced integral homology of X is one copy of Z in degree d and one in degree d+k, with d,k positive. Then k is odd. The reduced integral homology of X/C_l has Z in degrees d and d+k, and Z/l in each degree d+j for odd 0<j<k, and zero otherwise. The quotient map is an isomorphism on H_d and has absolute degree l on H_(d+k). In particular for k=1 both endpoint spaces have torsion-free homology, but the cofiber of the quotient map retains Z/l in degree d+1.

Proof. Use the relative cellular chain complex C=C_*(X,A;Z), which is bounded and free over R=Z[C_l]. The coinvariant complex is the relative chain complex of (X/C_l,A). The two homology modules of C are trivial (an odd-order group cannot act nontrivially on Z). The double complex of the period-two free group resolution tensored over R with C computes quotient homology, by first taking horizontal homology. In the other order, E2_(s,t)=H_s(C_l,H_t(C)); there are only two rows. The sole candidate differential is d_(k+1) from (s,d) to (s-k-1,d+k). Over Z the rows are Z in column zero, Z/l in positive odd columns, and zero elsewhere. Bounded abutment requires the differential to be an isomorphism far out in the odd columns, hence k is odd.

For precision at the left edge, the cyclic resolution has alternate differentials g-1 and 1+g+...+g^(l-1). Dropping its first two columns and identifying the remaining columns with the original defines a degree-minus-two chain map on the total complex (zero on the discarded columns). It induces the periodic shift on E2, commuting with the sole differential. Thus all d_(k+1) with positive odd target column are isomorphisms, not merely those far out. Column zero in the upper row has no integral incoming differential, since k+1 is positive even. The integral spectral sequence gives one Z in bottom degree, the stated intermediate torsion, and an exact sequence 0 -> Z -> H_(d+k)(X/C_l) -> Z/l -> 0, where the injection is induced by the quotient. There are no other terms.

To distinguish the split from the nonsplit extension, run the same argument with F_l. Both rows now have a line in every column; the periodicity map on the trivial modules is an isomorphism even from column two to zero (both differentials become zero). Hence the differential onto every upper-row column, including zero, is an isomorphism. Only columns 0 through k of the lower row survive; in total degree d+k+1 the mod-l homology is zero. Universal coefficients forbid l-torsion in integral degree d+k, so the top injection has index exactly l. Taking column zero of the bottom row identifies the bottom quotient map as an isomorphism. These edge maps are induced by C into its coinvariants, as seen by the inclusion of resolution column zero followed by the augmentation. Standard reference for the double-complex setup: [Brown, Cohomology of Groups, Chapter VII](https://link.springer.com/book/10.1007/978-1-4684-9327-6).

For the flag example the rotation has two fixed vertices, which span a fixed edge. A transitive simplex has a unique vertex order and so cannot be inverted. The lemma gives degrees 1 and 7 without a Smith computation of the quotient. The quotient is simply connected by lifting an edge loop at a fixed vertex. Relative Hurewicz then gives the wedge S^3 v S^4, as it does upstairs. The map cofiber is simply connected, with only reduced H4=Z/7; realizing a generator by Hurewicz and extending over the degree-seven attaching map gives a homology equivalence from M(Z/7,4), hence a homotopy equivalence. This is a statement about an actual map between finite flags, not about the exterior of a wild sphere or a solution of Chan–Pak.

## Independent finite replay

The following verifies the modular ranks of the quotient and of the induced map, using the canonical transitive order to orient each cell. The rows at primes 2, 7, 11 all have Betti ranks (1,0,0,1,1,0,0,0); the two induced ranks are (1,1), (1,0), (1,1), respectively. Orbit cell counts are (4,18,68,150,181,112,31,3).
```js

const A=[142,284,568,1136,2145,4163,8199,19326,22141,27771,22775,29039,25311,17855,32895,16383];
const rot=v=>v<14?7*Math.floor(v/7)+(v+1)%7:v;
for(let i=0;i<16;i++)for(let j=0;j<16;j++)
 if(((A[i]>>>j)&1)!==((A[rot(i)]>>>rot(j))&1))throw Error("not an automorphism");
const order=new Map([[0,[]]]), F=Array.from({length:8},()=>[]);
for(let s=1;s<65536;s++)for(let v=0;v<16;v++)if((s>>v)&1){
 const t=s^(1<<v);
 if(order.has(t)&&(A[v]&t)===t){const a=[v,...order.get(t)];order.set(s,a);F[a.length-1].push(s);break;}
}
const shift=s=>order.get(s).reduce((m,v)=>m|(1<<rot(v)),0);
const orb=s=>{let x=s;for(let i=0;i<6;i++){s=shift(s);x=Math.min(x,s);}return x;};
const q=new Map([...order.keys()].map(s=>[s,orb(s)])), Q=F.map(f=>f.filter(s=>q.get(s)===s));
function image(p, rows, cols, project, paired=null){
 const ix=new Map(rows.map((s,i)=>[s,i])), basis=new Map(), cycles=[];
 const mod=x=>(x%p+p)%p;
 function add(a,j,x){const z=mod((a.get(j)||0)+x);if(z)a.set(j,z);else a.delete(j);}
 for(const s of cols){
   const a=new Map(), b=new Map(paired?[[paired.get(s),1]]:[]);
   if(order.get(s).length>1)order.get(s).forEach((v,i)=>add(a,ix.get(project.get(s^(1<<v))),i%2?-1:1));
   while(a.size){
     const j=Math.min(...a.keys()), x=a.get(j);
     if(!basis.has(j)){
       let y=1;while(mod(x*y)!==1)y++;
       basis.set(j,[new Map([...a].map(([k,v])=>[k,mod(y*v)])),
                    new Map([...b].map(([k,v])=>[k,mod(y*v)]))]);break;
     }
     const [u,w]=basis.get(j);
     for(const [k,v] of u)add(a,k,-x*v);
     for(const [k,v] of w)add(b,k,-x*v);
   }
   if(!a.size&&paired)cycles.push(b);
 }
 return {basis,cycles};
}
const id=new Map([...order.keys()].map(s=>[s,s]));
const result={};
for(const p of [2,7,11]){
 const up=F.map((f,d)=>image(p,F[d-1]||[],f,id,q));
 const down=Q.map((f,d)=>image(p,Q[d-1]||[],f,q));
 const b=down.map((u,d)=>Q[d].length-u.basis.size-(down[d+1]?.basis.size||0));
 const r=[3,4].map(d=>{
   const B=new Map([...(down[d+1]?.basis||[])].map(([j,[a]])=>[Q[d][j],a]));
   let added=0;
   for(const c of up[d].cycles){
     const a=new Map([...c].map(([s,x])=>[Q[d].indexOf(s),x]));
     while(a.size){
       const j=Math.min(...a.keys()), x=a.get(j), w=B.get(Q[d][j]);
       if(!w){let y=1;while(x*y%p!==1)y++;
         B.set(Q[d][j],new Map([...a].map(([k,v])=>[k,y*v%p])));added++;break;}
       for(const [k,v] of w){const z=((a.get(k)||0)-x*v)%p;if(z)a.set(k,(z+p)%p);else a.delete(k);}
     }
   }
   return added;
 });
 result[p]={b,r};
}
if(Q.map(x=>x.length).join()!=="4,18,68,150,181,112,31,3"||
 JSON.stringify(result)!==JSON.stringify({2:{b:[1,0,0,1,1,0,0,0],r:[1,1]},7:{b:[1,0,0,1,1,0,0,0],r:[1,0]},11:{b:[1,0,0,1,1,0,0,0],r:[1,1]}})) throw Error(JSON.stringify({counts:Q.map(x=>x.length),result}));

```
