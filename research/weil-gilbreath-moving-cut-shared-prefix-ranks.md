# Exact shared-prefix width for a moving Gilbreath cut

The [fixed-cut curried-rank calculation](https://github.com/eliottcassidy2000/math/blob/baf4ecd62a3881f5a257adbb1102392cc42d9be2/research/gilbreath-full-conductor-curried-rank.md) has optimal width 45 for one marked arc. What if its location is undecided until the last prime coordinate is read? This is the shared-versus-late-choice distinction from the [named-degree read budget](https://github.com/eliottcassidy2000/abstract-structures/blob/37fecc65922dd71615d5f784eee95d781957626f/marked-matching-walk/named-degree-query-budgets-and-path-return.md) and [rotating bank overlap](https://github.com/eliottcassidy2000/math/blob/8ece98298f0d85028c2db2236fb9668a82c6e5f4/research/reconnection-rotating-pools-projector-overlap.md), applied here to exact linear coordinates rather than probabilities.

Take W=255255, unit coordinates in CRT order, b=5141, and let T_t be the fully centered indicator of {u : [u−(b+t)] mod W ≥127627}. The coordinates retained are those needed after every strict prefix of primes, with the same maps and state spaces for all offsets t in [−R,R]. Only the final evaluation may see the offset. Put the dimension-one centered mod-3 factor first without loss. The exact optimal peak widths are:

| Radius R | 0 | 1 | 2 | 5 | 10 | 20 | 40 | 100 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Shared peak width | 45 | 45 | 45 | 45 | 48 | 56 | 86 | 157 |

At radius 100 one optimal order is 3,5,7,11,17,13; the intermediate ranks are 1,3,15,135,157. Exactly six of the 120 nontrivial-factor orders attain the optimum (36 of 720 with the scalar factor freely inserted). For **all** translations, the exact optimal peak is 1485, attained by leaving the dimension-15 prime factor last. The model is an exact linear bank, not a bound on reading the original interval directly.

## Why only the boundary updates matter

For a prefix I let L_I be the span of all columns of all T_t flattened across that prefix. Its dimension is a necessary state size. It is sufficient at all prefixes simultaneously: L_(I+j) lies in L_I ⊗ V_j, since expansion in the local basis of V_j gives columns of previous flattenings. Pick bases of the L's and expand their vectors recursively in that inclusion. All prefix maps then work for every t, and the final linear functional may use the final prime coordinate and t. A protocol required to finish reading even the final prime before learning t is a different, stricter model.

The whole offset bank spans one base tensor T_0 and its consecutive differences. Moving the cut one place removes the unit at one boundary and adds the unit at the other, if they exist; an active endpoint contributes the pure tensor of centered point vectors, and an inactive endpoint is zero. On every proper prefix with a nontrivial-factor suffix, if both endpoints are active, the two suffix vectors are independent: their residue coordinates differ at every factor (since the boundary separation is coprime to W), and centered point vectors at two distinct residues are independent in any factor of dimension at least two. Thus the image of the two-endpoint difference across the cut is the span of the two individual prefix point vectors. With a single active endpoint add only one. This proves the exact formula

    L_I = span(base flattening columns,
               centered prefix point vectors of active boundary residues).

This is a marked version of moving an interval count by its two short strips. It neither assumes reflection symmetry nor replaces the [proper-wheel route veto](https://github.com/eliottcassidy2000/each-problem/blob/60635dc1cc0d83d373f6138214d41e949bec7d5a/gilbreath/three-loss-proper-wheel-route-cuts-and-full-conductor-blindness.md). In the all-translates case every unit occurs at a boundary, the pure prefix point vectors span the whole prefix space, and the smallest possible largest strict prefix dimension is the full dimension 22275 divided by the largest last-factor dimension 15.

## Exact finite rank certificates

Drop the last local coordinate in each zero-sum factor, an injective chart. Integer point vectors in that chart are d_i·e_x−1 restricted to the first d_i−1 coordinates, with d_i=p_i−1. For each prefix, a modular rank using prime 65521 gives a lower bound over the rationals. The rank of the single base flattening is known exactly from the fixed-cut note (including its exceptional 134), so the rational upper bound is the smaller of the prefix dimension and the base rank plus the number of distinct added prefix residue tuples. For all table entries, minimizing the lower bounds and minimizing the upper bounds over all orders give the same peak. At radius 100 the winning six orders also agree in both bounds. The proof holds over the reals because rational columns have the same rank after extension of scalars.

Executable replay (ordinary JavaScript, no libraries):

```js
const ps=[3,5,7,11,13,17],W=255255,H=127627,N=92160,P=65521;
const d=ps.map(p=>p-1),e=ps.map(p=>p-2),a=new Int32Array(N);
const cut=5141;
for(let u=0;u<W;u++){let k=0;for(const p of ps){let r=u%p;if(!r){k=-1;break;}k=k*(p-1)+r-1;}if(k>=0)a[k]=+((u-cut+W)%W>=H);}
let st=N;for(const b of d){st/=b;for(let i=0;i<N;i+=st*b)for(let j=0;j<st;j++){let s=0;for(let k=0;k<b;k++)s+=a[i+j+k*st];for(let k=0;k<b;k++){const m=i+j+k*st;a[m]=b*a[m]-s;}}}
function inv(x){let y=1,k=P-2;while(k){if(k&1)y=y*x%P;x=x*x%P;k>>=1;}return y;}
const unit=x=>ps.every(p=>x%p!==0);
const windows=[0,1,2,5,10,20,40,100];
const res={};
for(let mask=2;mask<62;mask+=2){
 let ix=[],js=[];for(let i=0;i<6;i++)((mask>>i)&1?ix:js).push(i);
 const nr=ix.reduce((r,i)=>r*e[i],1),nc=22275/nr;
 const A=Array.from({length:nc},()=>new Int32Array(nr));
 for(let j=0;j<N;j++){
  let k=j,x=0,y=0,r=1,s=1,ok=true;
  for(let i=5;i>=0;i--){const v=k%d[i];k=(k-v)/d[i];if(v>=e[i]){ok=false;break;}if((mask>>i)&1){x+=r*v;r*=e[i];}else{y+=s*v;s*=e[i];}}
  if(ok)A[y][x]=(a[j]%P+P)%P;
 }
 const basis=new Map();
 function add(v){
  for(let j=0;j<nr;j++){const x=v[j];if(!x)continue;const b=basis.get(j);if(b){for(let l=j;l<nr;l++)v[l]=(v[l]-x*b[l]%P+P)%P;}else{const z=inv(x);for(let l=j;l<nr;l++)v[l]=v[l]*z%P;basis.set(j,v);return;}}
 }
 for(const col of A){add(col);if(basis.size===nr)break;}
 const base=basis.size, out=[], ups=[], us=new Set();
 let old=0;
 for(const R of windows){
  for(let off=-R;off<R;off++)if(off< -old || off>=old) for(const u of [cut+off,cut+H+off])if(unit(u)){
    const key=ix.map(i=>u%ps[i]).join(); if(us.has(key))continue;us.add(key);
    if(basis.size<nr){
      let V=[1];for(const i of ix){const c=(u%ps[i])-1;V=V.flatMap(x=>Array.from({length:e[i]},(_,j)=>(x*(j===c?d[i]-1:-1)%P+P)%P));}
      add(Int32Array.from(V));
    }
  }
  out.push(basis.size);ups.push(Math.min(nr,base+us.size));old=R;
 }
 res[mask]={out,ups,nr,nc};
}
function go(p,ls, out){if(!ls.length){out.push(p);return;}for(const i of ls)go([...p,i],ls.filter(x=>x!==i),out);}
const pp=[];go([],[1,2,3,4,5],pp);
const widths=windows.map((r,j)=>{const v=pp.map(p=>{let m=0;const rr=[];for(let i=0;i<4;i++){m|=1<<p[i];rr.push([res[m].out[j],res[m].ups[j]]);}return {p:p.map(i=>ps[i]),rr,w:Math.max(...rr.map(a=>a[0])),u:Math.max(...rr.map(a=>a[1]))};});const lo=Math.min(...v.map(x=>x.w)),hi=Math.min(...v.map(x=>x.u));return {r,lo,hi,lowN:v.filter(x=>x.w===lo).length,highN:v.filter(x=>x.u===hi).length,good:v.find(x=>x.u===hi)};});
if(widths.some(({lo,hi},i)=>lo!==hi||lo!==[45,45,45,45,48,56,86,157][i]))throw Error("peak");
if(widths[7].lowN!==6||widths[7].highN!==6)throw Error("orders");
console.log(widths);
```

The difference between 45 and 157 concerns shared read coordinates for a family of exact cuts. It neither strengthens nor weakens the separate threshold on actual mod-15 prime counts. No prime histogram or analytic estimate is assumed or obtained.
