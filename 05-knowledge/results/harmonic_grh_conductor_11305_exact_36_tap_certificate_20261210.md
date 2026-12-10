# Conductor 11305 needs exactly 36 zero-protecting taps

December 10, 2026. The final orders of q=5·7·17·19=11305 are (4,6,16,18), with conflicting pairs (4,16) and (6,18). The [two-cube cancellation bound](harmonic_grh_disjoint_conflicts_cube_rank_support_bound_20261210.md) reduces the open range to 32–36 and shows any candidate below 36 has exactly three addresses on every axis. An exact support and cyclotomic-trace replay now excludes 32–35. The six-by-six block tensor gives 36 because the two block cyclotomic fields, Q(ζ_16) and Q(ζ_18)=Q(ζ_9), are disjoint and their positive traces multiply.

The certificate is against arbitrary nonnegative integer shared-zero multiplicity assignments. It neither asserts such assignments occur nor proves a prime bound.

## Why the enumeration covers every possible smaller probe

The support lies in one final-kernel coset since each costs at least 16; the identity coefficient must be nonzero by averaging primitive multipliers, so this is the identity coset. All axes have exactly three sites by the previous bound. In particular fix the order-four axis. Its identity slice is complete for the remaining conflict and thus needs at least 12 sites. If both nonidentity slices were minimum (eight), the sum-of-two-cubes obstruction would apply. If neither was minimum, the total would be ≥36. Thus precisely one is minimum. With total <36, at least one other slice must be second-layer (12), because a slice above that layer has at least 14. By swapping the two nonidentity labels, arrange the minimum slice at label 1; the second-layer slice is at 0 or 2. The third slice is minus their sum.

A minimum three-axis slice is an alternating two-tap cube. A second-layer one is either a three-tap word times two differences or a signed 3×3 six-cycle times one difference, by [Gauss's support classification](https://github.com/eliottcassidy2000/math/commit/0d32ea22f5c03954b44aac34348859788906fed0). These have at most three combined parameters with the minimum slice. To enumerate all smaller supports, include the full parameter space and every nonzero subspace cut out by one or two independent vanishing cell equations. That misses no cancellation pattern since any nonzero parameter point satisfies at most d−1 independent zero equations in dimension d≤3. A support on a subspace means the union of its generically nonzero coordinates; points with further zeros are covered by the smaller subspaces.

Every identity slice on one axis must have ≥12 sites, every nonzero other slice ≥8, and the identity slice on the complement of either conflict pair must have ≥6. Applying just those structural filters leaves **eleven one-dimensional coefficient templates**, all of support 34, up to swapping nonidentity labels on individual axes. In particular no trace search is needed to exclude 32, 33, or 35.

## Exact trace check

For a rational probe, all primitive multipliers must have normalized Galois traces of one strict sign: otherwise zero trace or opposite traces give a nonnegative cancellation by averaging their complete orbits. Conversely a strict common sign is sufficient. After anchoring the identity, choose the two other residue labels independently up to multiplication by a unit on each axis; this preserves the collection of primitive phase rows. There are 3,10,33,52 ordered address-pair orbits for orders 4,6,16,18. Their product is 51,480. For each of the eleven templates, none of those address choices passes the strict trace-sign test.

Reproducible integer-only JavaScript (all trace integers and intermediate scalar products below fit exactly in Number). A template stores its sixteen nonidentity cells; these are also its coefficients in the tensor basis of differences from identity. The two block trace vectors therefore contract with a 4×4 matrix.

```js
const pairs=[[0,1],[0,2],[1,2]], cubes=[], second=[];
const encode=t=>t.reduce((s,x)=>3*s+x,0);
const make=(arr,k)=>{let w=new Array(3**k).fill(0);for(const [x,c] of arr)w[encode(x)]=c;return w};
const vec=p=>Array.from({length:3},(_,j)=>j===p[0]?1:j===p[1]?-1:0);
function tens(vs){let a=[1];for(let v of vs)a=a.flatMap(x=>v.map(y=>x*y));return a;}
for(let a of pairs)for(let b of pairs)for(let c of pairs)cubes.push(tens([vec(a),vec(b),vec(c)]));
for(let i=0;i<3;i++)for(let a of pairs)for(let b of pairs){
  let vs=[vec(a),vec(b)];
  second.push([[1,-1,0],[1,0,-1]].map(t=>{let u=[...vs];u.splice(i,0,t);return tens(u)}));
}
const pm=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
for(let i=0;i<3;i++)for(let p of pm)for(let a of pairs){
 let cells=[];
 for(let v=0;v<3;v++)for(let j=0;j<3;j++)for(let k=0;k<3;k++){
   let s=[j,k];s.splice(i,0,v);
   cells.push([s,k===p[j]?0:k===p[(j+1)%3]?vec(a)[v]:-vec(a)[v]]);
 }
 second.push([make(cells,3)]);
}
const coords=Array.from({length:81},(_,i)=>[Math.floor(i/27),Math.floor(i/9)%3,Math.floor(i/3)%3,i%3]);
const inner=coords.map((a,i)=>a.every(Boolean)?i:-1).filter(i=>i>=0),swaps=[];
for(let r=0;r<16;r++)swaps.push(inner.map(i=>encode(coords[i].map((x,k)=>x&&(((r>>k)&1)?3-x:x)))));
function gcd(a,b){while(b)[a,b]=[b,a%b];return Math.abs(a)}
function norm(a){let g=a.reduce(gcd,0)*Math.sign(a.find(Boolean)||1);return g?a.map(x=>x/g):a;}
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const found=new Map();
for(let T of cubes)for(let S of second)for(let l of [0,2]){
 let W=[...S.map(s=>coords.map((_,i)=>{let j=Math.floor(i/27);return j===l?s[i%27]:j===2-l?-s[i%27]:0;})),
 coords.map((_,i)=>{let j=Math.floor(i/27);return j===1?T[i%27]:j===2-l?-T[i%27]:0;})];
 let d=W.length, rows=coords.map((_,i)=>W.map(w=>w[i]));
 let obs=[...new Map(rows.map(norm).filter(x=>x.some(Boolean)).map(x=>[x.join(","),x])).values()];
 let spaces=[Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>i===j?1:0))];
 if(d===2)for(let a of obs)spaces.push([norm([-a[1],a[0]])]);
 else{
   for(let a of obs){
     let j=a.findIndex(Boolean),B=[];
     for(let i=0;i<3;i++)if(i!==j){let b=[0,0,0];b[i]=a[j];b[j]=-a[i];B.push(norm(b));}
     spaces.push(B);
   }
   for(let i=0;i<obs.length;i++)for(let j=i+1;j<obs.length;j++){
     let b=norm(cross(obs[i],obs[j]));if(b.some(Boolean))spaces.push([b]);
   }
 }
 for(let B of spaces){
   let mask=rows.map(row=>B.some(b=>dot(row,b)!==0)), size=mask.reduce((s,x)=>s+x,0);
   if(size<32||size>35)continue;
   let ok=true;
   for(let j=0;j<4;j++){
     let cnt=[0,0,0];coords.forEach((x,i)=>{if(mask[i])cnt[x[j]]++;});
     if(cnt[0]<12||cnt[1]<8||cnt[2]<8)ok=false;
   }
   for(let [i,j] of [[0,2],[1,3]])if(coords.reduce((s,x,k)=>s+(mask[k]&&x[i]===0&&x[j]===0),0)<6)ok=false;
   if(!ok)continue;
   if(size!==34||B.length!==1)throw Error("unexpected template");
   let v=rows.map(row=>dot(row,B[0])),key=null,best=null;
   for(let J of swaps){let a=norm(J.map(i=>v[i])),h=a.join(",");if(key===null||h<key){key=h;best=a;}}
   found.set(key,best);
 }
}
if(found.size!==11)throw Error("template count");

function mf(n){let v=n,phi=n,mu=1;for(let p=2;p*p<=v;p++)if(v%p===0){phi-=phi/p;v/=p;mu=-mu;if(v%p===0)mu=0;while(v%p===0)v/=p;}if(v>1){phi-=phi/v;mu=-mu;}return [mu,phi]}
function triples(m){
 let units=Array.from({length:m-1},(_,i)=>i+1).filter(i=>gcd(i,m)===1),s=[];
 for(let a=1;a<m;a++)for(let b=1;b<m;b++)if(a!==b&&units.every(u=>(a*u%m)*m+b*u%m>=a*m+b))s.push([a,b]);
 return s;
}
function menus(m,n){
 let L=m*n/gcd(m,n),phi=mf(L)[1],tr=z=>{let [x,y]=mf(L/gcd(L,z));return phi*x/y},out=[];
 for(let P of triples(m))for(let Q of triples(n)){
   let rows=new Map();
   for(let i=1;i<m;i++)for(let j=1;j<n;j++){
     let v=P.flatMap(a=>Q.map(b=>{let x=i*a*L/m,y=j*b*L/n;return phi-tr(x)-tr(y)+tr(x+y)}));
     rows.set(v.join(","),v);
   }
   out.push([...rows.values()]);
 }
 return out;
}
const A=menus(4,16),B=menus(6,18);
if(A.length*B.length!==51480)throw Error("address count");
for(const v of found.values()){
 const M=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>v[(i>>1)*8+(j>>1)*4+(i&1)*2+(j&1)]));
 for(const as of A){
   let aa=as.map(a=>a.map((_,k)=>a.reduce((s,y,j)=>s+y*M[j][k],0)));
   for(const bs of B){
     let st=0,ok=true;
     for(const a of aa){for(const b of bs){let sg=Math.sign(dot(a,b));if(!sg||(st&&sg!==st)){ok=false;break;}st=sg;}if(!ok)break;}
     if(ok)throw Error("a smaller separating probe");
   }
 }
}
```

The computation tests sign feasibility, not sampled zero locations. In particular it includes rational coefficients of arbitrary magnitudes because the finite support sieve leaves only one-dimensional template families.
