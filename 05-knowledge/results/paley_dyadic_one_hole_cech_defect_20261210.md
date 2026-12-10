# The Cech defect of the dyadic one-hole census

Following [the exact one-hole onset](https://github.com/eliottcassidy2000/math/commit/bddf00ed00428172f190a373d7fef22b4a8816f5), [the full Hilbert numerator](https://app.slack.com/archives/C0CR5PHT4LR/p1796905579806939) and [the independent marked gluing examples](https://github.com/eliottcassidy2000/math/commit/19128c81), compute the actual two-chart gluing defect for the one-hole semigroup ring. This is a calculation in the census ring, not in Habiro cohomology.

Over every coefficient field, for J≥13 the ring has depth one at its graded maximal ideal. Write J=2k+r. The first local cohomology has length **48k−114** if r=0 and **18k+66** if r=1. Its highest nonzero degree is 9, with dimension 8 for either parity. If u,v are the two degree-one endpoint monomials, the least n with (u,v)^n annihilating the defect is **7** for even J and **6** for odd J. These endpoint actions are ordinary module actions, not Frobenius powers.

| Degree | dim for even J | dim for odd J |
|---:|---:|---:|
| 1 | 2k−8 | 2k−8 |
| 2 | 6k−23 | 3k−5 |
| 3 | 8k−27 | 3k+3 |
| 4, 5, 6 (each) | 8k−19 | 3k+11 |
| 7 | 6k−11 | k+19 |
| 8 | 2k+4 | 16 |
| 9 | 8 | 8 |

Other degrees are zero. The endpoint socle, meaning the intersection of the kernels of u and v, is concentrated in degrees 6 to 9: dimensions (4,2k−3,2k−4,8) for even J and (2k−8,k+3,8,8) for odd J.

## Two charts versus normalization

Let A be the graded monoid algebra of the labels, and view the charts A[u⁻¹], A[v⁻¹] inside the group algebra of the full label group, using monomial bases even if the phase torsion is in the coefficient characteristic. Endpoint monomials act injectively. The ideal (u,v) has radical equal to the positive-degree ideal: a positive multiple of each degree-one label lies in the two-endpoint lattice and cone, so its monomial power is a product of endpoints. The [two-localization Cech complex](https://stacks.math.columbia.edu/download/local-cohomology.pdf#page=39) gives H⁰=0 and H¹=(A[u⁻¹]∩A[v⁻¹])/A. This intersection is not the full normalization in general.

For each class modulo the two endpoints, label a monomial by its two integer ray coordinates after removing the fractional part. A’s monomials form an upward subset in these two coordinates. Inverting the first ray retains only the lower bound for the second coordinate, and conversely. The intersection therefore fills precisely the rectangle above the two coordinate minima. The deficiency is the missing points **inside** that rectangle, not the entire boundary deficit relative to the saturation.

## Recover both charts from a single slice

Use cost-and-phase coordinates, suppressing degree, and let γ be the maximal-cost label, so multiplying by u preserves the label and v adds γ. The exact onset proof shows that S₁₀ has a single interval in every quotient class modulo γ, that all classes are present, and that subsequent degrees only pad by the two endpoints. Thus both coordinate minima in every class are already attained in S₁₀. Write M_e for the degree-e basis labels of H¹. Then for 0≤e≤10:

    M_e = (S₁₀ ∩ (S₁₀ − (10−e)γ)) minus S_e.

Indeed the intersection asks whether padding to degree ten by only u or only v succeeds. Inside the two-chart rectangle and at e≤10, both padded points remain within the edges of the degree-ten interval. Conversely the two conditions imply the two lower bounds. At e≥10 the defect vanishes by the endpoint recurrence. Negative degrees cannot occur inside a rectangle that is itself in the nonnegative ray cone.

To test u^(n−j)v^j on M_e, count M_e ∩ (M_(e+n)−jγ). Different input basis labels have different shifted targets, so the count is the rank, in any coefficient characteristic. Taking n=1 and intersecting both kernels gives the socle. The tables are certified by affine step-six interval operations as before: all shifts by γ preserve the property that slopes are multiples of six, residue keys do not change with k, and every comparison records its exact eventual cutoff. The earlier depths J≥13 below that cutoff are checked exactly. The certifying replay is below.

~~~js
function certificate(r,k=null){
 const pmod=(x,m)=>(x%m+m)%m;
 const plus=([a,b],[c,d])=>[a+c,b+d], mul=([a,b],n)=>[a*n,b*n];
 const shift=([a,b],n)=>[a,b+n];
 const same=(a,b)=>a[0]===b[0]&&a[1]===b[1];
 let cutoff=3;
 function cmp(a,b){
   let s=a[0]-b[0],t=a[1]-b[1];
   if(k!==null)return Math.sign(s*k+t);
   if(s){ // Strict asymptotic sign must already hold on the certified tail.
     cutoff=Math.max(cutoff,Math.floor(-t/s)+1);
     return Math.sign(s);
   }
   return Math.sign(t);
 }
 const phaseAdd=([o,b,p],[u,c,q])=>[(o+u)%4,(b+c)%2,(p+q)%8];
 const low = z=>[0,3*(2+z)-1], hi=z=>[6,3*(r-2-pmod(r-2-z,2))-1];
 const L=[6,3*r-1], gam=[1,0,1];
 const E=[low(0),hi(0),[[0,0,1],[0,0,7]]];
 const O=[low(1),hi(1),[1,3,5,7].map(t=>[0,0,t])];
 const P=[shift(L,-3),shift(L,-3),(r===0?[1,3,5,7]:[1,7]).map(t=>[0,1,t])];
 const T=[L,L,[1,3,5,7].map(t=>[1,(t>>1)%2,r===1?t:(t%4===1?1:7)])];
 const ty=[E,O,P,T];
 const phase=[];
 for(const [,,G] of ty){
   const powers=[[[0,0,0]]];
   for(let i=1;i<=11;i++){
     const s=new Map();
     for(const g of powers[i-1])for(const h of G){
       const z=phaseAdd(g,h);s.set(String(z),z);
     }
     powers.push([...s.values()]);
   }
   phase.push(powers);
 }
 function put(map,g,a,b){
   const key=[...g,pmod(a[1],6)].join(',');
   if(!map.has(key))map.set(key,[]);
   map.get(key).push([a,b]);
 }
 function pieces(e){
   const map=new Map();
   function run(i,left,a,b,G){
     if(i===4){for(const g of G)put(map,g,a,b);return;}
     for(let n=0;n<=left;n++){
       const [lo,hi]=ty[i],s=new Map();
       for(const g of G)for(const h of phase[i][n]){
         const z=phaseAdd(g,h);s.set(String(z),z);
       }
       run(i+1,left-n,plus(a,mul(lo,n)),plus(b,mul(hi,n)),[...s.values()]);
     }
   }
   run(0,e,[0,0],[0,0],[[0,0,0]]);
   return map;
 }
 function merge(map) {
   for(const [key,A] of map){
      A.sort((x,y)=>cmp(x[0],y[0])||cmp(x[1],y[1]));
      for(let i=1;i<A.length;i++)if(cmp(A[i-1][0],A[i][0])>0)throw Error('order');
      const B=[];
      for(const [a,b] of A){
        const prev=B.at(-1);
        if(!prev||cmp(a,shift(prev[1],6))>0)B.push([a,b]);
        else if(cmp(b,prev[1])>0)prev[1]=b;
      }
      map.set(key,B);
   }
   return map;
 }
 function size(M){
   let a=0,b=0;
   for(const A of M.values())for(const [[s,t],[u,v]] of A){a+=(u-s)/6;b+=(v-t)/6+1;}
   return k===null?[a,b]:a*k+b;
 }
 function eq(X,Y){
   if(X.size!==Y.size)return false;
   const equiv=(a,b)=>k===null?same(a,b):cmp(a,b)===0;
   for(const [key,A] of X){
     const B=Y.get(key);
     if(!B||A.length!==B.length||A.some(([a,b],i)=>!equiv(a,B[i][0])||!equiv(b,B[i][1])))return false;
   }
   return true;
 }

 function translate(M,n){
   const R=new Map();let z=[0,0,0];
   for(let j=0;j<((n%8+8)%8);j++)z=phaseAdd(z,gam);
   const t=mul(L,n);
   for(const [key,A] of M){
     const g=key.split(',').slice(0,3).map(Number);
     for(const [a,b] of A)put(R,phaseAdd(g,z),plus(a,t),plus(b,t));
   }
   return R;
 }
 function intersect(X,Y){
   const Z=new Map();
   for(const [key,A] of X){
     const B=Y.get(key)||[]; const C=[];
     let i=0,j=0;
     while(i<A.length&&j<B.length){
       const [a,b]=A[i],[c,d]=B[j];
       const lo=cmp(a,c)<0?c:a,hi=cmp(b,d)<0?b:d;
       if(cmp(lo,hi)<=0)C.push([lo,hi]);
       if(cmp(b,d)<0)i++;else j++;
     }
     if(C.length)Z.set(key,C);
   }
   return Z;
 }
 function subtract(X,Y){
   const Z=new Map();
   for(const [key,A] of X){
     const B=Y.get(key)||[];const C=[];
     for(const [start,end] of A){
       let a=start;
       for(const [c,d] of B){
         if(cmp(d,a)<0)continue;
         if(cmp(c,end)>0)break;
         if(cmp(c,a)>0)C.push([a,shift(c,-6)]);
         a=shift(d,6);
         if(cmp(a,end)>0)break;
       }
       if(cmp(a,end)<=0)C.push([a,end]);
     }
     if(C.length)Z.set(key,C);
   }
   return Z;
 }
 const S10=merge(pieces(10));
 const holes=Array.from({length:11},(_,e)=>subtract(intersect(S10,translate(S10,e-10)),merge(pieces(e))));
 const soc=holes.map((M,e)=> subtract(subtract(M,holes[e+1]||new Map()),translate(holes[e+1]||new Map(),-1)));
 const alive=Array.from({length:10},(_,n)=> holes.slice(0,10-n).map((M,e)=>Array.from({length:n+1},(_,j)=>size(intersect(M,translate(holes[e+n],-j))))));
 return {cutoff,holes:holes.map(size),soc:soc.map(size),alive};
}
const expected=[
 [[0,0],[2,-8],[6,-23],[8,-27],[8,-19],[8,-19],[8,-19],[6,-11],[2,4],[0,8],[0,0]],
 [[0,0],[2,-8],[3,-5],[3,3],[3,11],[3,11],[3,11],[1,19],[0,16],[0,8],[0,0]]
];
const socle=[
 [[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[0,4],[2,-3],[2,-4],[0,8],[0,0]],
 [[0,0],[0,0],[0,0],[0,0],[0,0],[0,0],[2,-8],[1,3],[0,8],[0,8],[0,0]]
];
const assert=(p,msg)=>{if(!p)throw Error(msg);};
for(let r=0;r<=1;r++) {
 const A=certificate(r), n=r?6:7;
 assert(String(A.holes)===String(expected[r])&&String(A.soc)===String(socle[r]),"tail table");
 assert(A.alive[n].flat().every(([a,b])=>!a&&!b),"tail vanishing");
 assert(A.alive[n-1].flat().some(([a,b])=>a>=0&&a*A.cutoff+b>0),"tail nonvanishing");
 for(let k=Math.ceil((13-r)/2);k<A.cutoff;k++){
   const B=certificate(r,k);
   assert(String(B.holes)===String(expected[r].map(([a,b])=>a*k+b)),"bridge table");
   assert(String(B.soc)===String(socle[r].map(([a,b])=>a*k+b)),"bridge socle");
   assert(B.alive[n].flat().every(x=>!x)&&B.alive[n-1].flat().some(x=>x>0),"bridge index");
 }
}
console.log("Both affine cohomology tables and exact nilpotence indices certified.");
~~~
