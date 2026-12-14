# A cap that also preserves the *next* prefix's binary cooling certificate

The [exact unit-height radius](https://github.com/eliottcassidy2000/math/blob/cb336fdd1e838a0e01c43aac4d0c989e0537c12b/research/gilbreath_one_pass_exact_unit_height_radius_20261214.md) checks the wall at the current step. The [binary-suffix certificate](https://github.com/eliottcassidy2000/math/blob/f9709104ff4ac250a0115092011b2add5dc82baf/research/gilbreath_terminal_fold_exact_suffix_mass_envelope_20261214.md) bounds the current step with a stronger hypothesis on the old drivers. The new cap computes which trial gaps leave the new right edge itself with that stronger certificate. It uses the same two-end interval principle as the [fixed-prefix chart solver](https://github.com/eliottcassidy2000/abstract-structures/blob/94f70ad97b2af6950876a9455cfd7997a9706647/abstract-concepts/right-edge-chart-residue-interval-fibres.md), but imposes stage-dependent height ceilings rather than supplied chart digits.

Work with half-gaps. Assume the old wall is 1, and let d_0,...,d_(m−1) be the old even right-edge drivers *divided by two*, excluding the final odd wall comparison. For a positive trial half-gap x, write

    e_0=x;  e_(i+1)=|e_i−d_i|;  C_i=1+#{j>i : e_j odd},  0≤i≤m.

The new wall is |2e_m−1|; the new right edge passes the binary cooling certificate exactly when e_i≤C_i at all i. This includes e_m≤1, hence wall 1. Moreover the next trial *after this one* is guaranteed wall 1 whenever its half-gap is at most 1 plus the number of odd drivers in e. Indeed each reverse step expands a safe interval [0,U] to [0,U+e_i] on the nonnegative integer lattice whenever e_i≤U. The binary ceilings imply this inequality successively with U initially 1, since the suffix sum is at least its count of odd entries. Returning wall 1 now does **not** suffice for passing the certificate: the old half-drivers (2,1) pass their binary budgets, but the safe launch x=3 gives e=(3,1,0), failing at e_0.

## Exact endpoint algorithm

For either parity of x, the parities of all e_i are fixed by that parity and the drivers. Thus each C_i is a fixed integer in that class. Use x=1 or x=2 as reference for the first positive point of its respective parity. At the final depth the admissible height lies in [0,1] with the required parity. Pull the connected component of the reference trace back through each fold, intersect with [0,C_i] and the prescribed parity lattice, and keep only the component containing the reference. Both inverse intervals are explicit translations, and adjacencies on the spacing-two lattice must be merged. The required output is the upper endpoint of the surviving component, or no cap in that class if the smallest positive reference fails.

Correctness follows from the 1-Lipschitz property: a parity-lattice interval maps to a parity-lattice interval, possibly a singleton. Such an interval containing the reference trace cannot jump over a forbidden component. Each backwards step is therefore exact for the contiguous cap and costs constant arithmetic. The first failing positive half-gap is the smaller of the two class endpoints plus two (or the failing class's initial point); this gives the largest cap of consecutive positive full even gaps. Zero is deliberately excluded: at the exact prime prefix ending in 29, the virtual zero passes the current wall test but fails the new edge's budget.

## Actual-prime replay

Through 12,000 true prefixes (ending the replay at prime 128203), **every genuine next gap passed the propagated binary certificate**, including all 13 records. After depth 100 the smallest cap was 84, at depth 104 with prefix endpoint 571 and actual gap 6. The full even trial gaps up to the indicated floored Cramér-scale cap all passed the propagated certificate after the following last checked failures:

| Cap | Number of failures | Last failed depth |
|---|---:|---:|
| log² p | 9 | 28 |
| 2 log² p | 69 | 84 |
| 4 log² p | 217 | 225 |

This differs from checking the current wall only. It does not establish that the propagated cap dominates the true gap, or dominates any fixed multiple of log² p, at all depths. In particular hypothetical altered prefixes have not been shown to satisfy the estimate repeatedly.

```js
function cap(D,m,A,eps){
 A[0]=eps;for(let i=0;i<m;i++)A[i+1]=Math.abs(A[i]-D[i]/2);
 if(A[m]>1)return -1;
 let L=A[m],U=A[m],C=1;
 for(let i=m-1;i>=0;i--){
  C+=A[i+1]&1;
  const d=D[i]/2, rr=A[i]&1, u=Math.min(C-((C-rr)&1),d+U);
  const a=Math.max(rr,d-U),b=Math.min(C-((C-rr)&1),d-L),c=d+L;
  if(a<=b&&c<=u&&b+2>=c){L=a;U=u;}
  else if(a<=A[i]&&A[i]<=b){L=a;U=b;}
  else if(c<=A[i]&&A[i]<=u){L=c;U=u;}
  else return -1;
 }
 return U;
}
const N=12000,S=new Uint8Array(220000),p=[];
for(let i=2;p.length<N+2;i++)if(!S[i]){
 p.push(i);if(i*i<S.length)for(let j=i*i;j<S.length;j+=i)S[j]=1;
}
let D=new Int32Array(N+3),next=new Int32Array(N+3),R=new Int32Array(N+3);D[0]=1;
let cut=[0,0,0],ct=[0,0,0],min=[Infinity],past=1,rec=0;
function logBounds(p){
 let a=1,e=0;while(2*a<=p){a*=2;e++;}
 const f=z=>{let y=z,s=0;for(let j=0;j<24;j++){s+=2*y/(2*j+1);y*=z*z;}return s;};
 const z=f((p-a)/(p+a))+e*f(1/3);
 return [z-1e-10,z+1e-10];
}
for(let n=1;n<=N;n++){
 const g=p[n+1]-p[n],u=cap(D,n-1,R,2),v=cap(D,n-1,R,1);
 const a=2*(Math.min(u<2?2:u+2,v<1?1:v+2)-1);
 if(g>a)throw Error("actual gap "+n);
 const [lo,hi]=logBounds(p[n]);
 for(let c=0;c<3;c++){
  const l=Math.floor(2**c*lo*lo/2),h=Math.floor(2**c*hi*hi/2);
  if(l!==h)throw Error("scale rounding");
  if(2*l>a){cut[c]=n;ct[c]++;}
 }
 if(n>=100&&a<min[0])min=[a,n,p[n],g,u,v];
 if(g>past){rec++;past=g;}
 next[0]=g;for(let j=0;j<n;j++)next[j+1]=Math.abs(next[j]-D[j]);
 if(next[n]!==1)throw Error("wall");[D,next]=[next,D];
}
if(p.at(-1)!==128203||cut.join()!=="28,84,225"||ct.join()!=="9,69,217"||
 min.join()!=="84,104,571,6,54,41"||rec!==13)throw Error("census");
```

The logarithm replay uses the atanh series at arguments in [0,1/3]. The geometric remainder after 24 terms is less than 10^−22 per call. The displayed conservative absolute padding on the resulting logarithm also exceeds double-rounding error for this range; both enclosing floors agree in all checks.
