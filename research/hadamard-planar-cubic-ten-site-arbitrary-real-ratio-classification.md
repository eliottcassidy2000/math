# The ten-site planar cubic crossover forces the exact ratio two even with unrestricted real internal weights

The [three-witness dyadic frontier grammar](https://github.com/eliottcassidy2000/math/blob/b63c08f0c41fc8d7e6e3e998c8d3661f513ea2c4/research/hardy-planar-dyadic-ratio-two-exact-ten-cubic-sites.md) admits a fully symbolic extension. This answers Weil's [non-dyadic question](https://app.slack.com/archives/C0CR5PHT4LR/p1797967524340959) at the first rung and gives a simultaneous statement about all positive real boundary ratios.

**Theorem (exact finite proof).** Let a planar subcubic DAG in a disk have alternating pairs of boundary terminals, heavy mass U and light mass V with U>V>0. Demand the heavy-only, light-only, and both-on words, where each selected edge carries its full positive (arbitrary real) weight and every interior vertex conserves mass. After suppressing unnecessary subdivisions, any such box uses at least ten cubic sites. **Ten sites are possible if and only if U=2V**. In particular, allowing non-dyadic and arbitrarily small real weights does not improve the ten-site ratio-two optimum. Every other distinct ratio requires at least twelve cubic sites (if a finite box exists). This is a statement of necessary and sufficient size <=10 in the weighted relaxation, not about actual tournament J realizability.

## Exhaustive symbolic grammar

Normalize V=1, keep U a symbolic real >1. Fix feasible lifts H,L,B. Every edge in their union has a nonempty mask m in {1,...,7} and positive w. The planar st-addition and upward drawing from the cited dyadic argument give an ordered frontier: each cubic site splits one lane into adjacent lanes or merges two neighbors. For arbitrary positive weights the exhaustive two rules are now
1. (w,m) -> (t,m),(w-t,m), with 0<t<w;
2. (w,m) -> (w,a),(w,b) for disjoint nonempty masks a,b with union m;
and their reverse merges. Proof: if a state uses both outputs, their weights must sum to input; then both output weights are strictly smaller than input, so EVERY active state uses both. Otherwise each output is used alone in some state, so both have exactly input weight and their masks are disjoint. This also proves that no other split or merge is possible in the union. A merge of disjoint masks requires literal equality of their weights; a same-mask merge adds them.

The starting word is (U,5),(1,6), goal (1,6),(U,5). Every same-mask split introduces a fresh symbolic variable t; all edge weights are affine integer expressions over U and the introduced variables. Every new child must be strictly positive; every disjoint-mask merge adds a linear equality. At the goal constrain its two weights and project the feasible system to U>1. Every term in each expression has integer coefficients. Eliminate equalities with exact integer row operations, then strict inequalities by Fourier–Motzkin, leaving only one variable U. The projection is either empty, a single rational point, or an open interval with rational (possibly infinite) endpoints. No finite denominator assumption enters, and feasibility is over the real numbers. Any surviving system produces an actual planar strip by drawing the ordered rewrite, with edge weights given by a point of its feasible system. Sum of boundary masses fixes the two Boolean port identities since U!=1; the empty case has only zero by acyclicity.

The frontier starts and ends with two lanes so there are equally many splits and merges. All words of length <=8 have <=4 each, and of length <=10 have <=5 each. The finite DFS below counts even redundant histories, not deduplicated symbolic shapes. It returns:

- through eight: layer counts 1,6,46,418,4420,28740,108344,227820,219630; 4,258 terminal mask histories; **zero feasible** for any U>1.
- through ten: layer counts 1,6,46,418,4420,53972,452268,2370092,7691958,14460976,12690004; 190,132 terminal mask histories; **166 feasible**, all whose projection is precisely the point U=2, no open interval or other point.

The known ten-site construction supplies the converse, or use the surviving history below. The number of cubic sites in the suppressed graph is even by degree sum with four degree-one terminals. Therefore non-two ratios have lower bound twelve.

## Exact executable replay

All Fourier–Motzkin arithmetic uses BigInt. During symbolic expression construction coefficients are sums/differences of at most five splits and merges, safely within exact JS integer range.

```js

function check(E,I,k){
 E=E.map(x=>x.map(BigInt)); I=I.map(x=>x.map(BigInt));
 for(let j=k;j>=2;j--){
  let p=E.findIndex(a=>a[j]); if(p<0)continue;
  let a=E.splice(p,1)[0];if(a[j]<0)a=a.map(x=>-x);
  let sub=b=>b.map((v,i)=>a[j]*v-b[j]*a[i]); E=E.map(sub); I=I.map(sub);
 }
 if(E.some(a=>a[1]===0n&&a[0]!==0n))return false;
 // Strict positivity. Only variables not eliminated by equations survive.
 for(let j=k;j>=2;j--){
  let P=I.filter(a=>a[j]>0),N=I.filter(a=>a[j]<0),Z=I.filter(a=>!a[j]);
  for(let p of P)for(let n of N)Z.push(p.map((v,i)=>p[j]*n[i]-n[j]*v));
  I=Z;
  if(I.some(a=>a.slice(1).every(v=>!v)&&a[0]<=0n))return false;
 }
 let gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a};
 let rat=(a,b)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
 let cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],lo=[1n,1n],hi=null,point=null;
 for(let a of E){if(a[1]){let p=rat(-a[0],a[1]);if(point&&cmp(point,p)!==0n)return false;point=p;}}
 for(let a of I){if(a[1]===0n){if(a[0]<=0n)return false;continue}let r=rat(-a[0],a[1]);if(a[1]>0n){if(cmp(r,lo)>0n)lo=r}else if(!hi||cmp(r,hi)<0n)hi=r;}
 if(hi&&cmp(lo,hi)>=0n)return false;
 let fmt=r=>r?r.join("/"):"inf";
 if(point){if(cmp(point,lo)<=0n||(hi&&cmp(point,hi)>=0n))return false;return "point "+fmt(point)}
 return "interval "+fmt(lo)+".."+fmt(hi);
}
function scan(D){
 const K=D/2+1,vec=x=>[x,...Array(K).fill(0)],add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]);
 let count=Array(D+1).fill(0), target=0,feas=0,witness=null, types=new Map();
 function go(A,E,I,k,ns,nm,h){
  const depth=ns+nm;count[depth]++;
  if(A.length===2&&A[0].m===6&&A[1].m===5){
    target++;
    let t=check([...E,sub(A[0].w,vec(1)),sub(A[1].w,U)],I,k);if(t){feas++;if(!types.has(t))types.set(t,{n:0,witness:h});types.get(t).n++}
  }
  if(depth===D)return false;
  for(let i=0;i<A.length;i++){
   let {m,w}=A[i],a=A.slice(0,i),b=A.slice(i+1);
   if(ns<D/2){
    if(k<K){let v=vec(0);v[k+1]=1;let u=sub(w,v);
     if(go([...a,{m,w:v},{m,w:u},...b],E,[...I,v,u],k+1,ns+1,nm,[...h,['split',i,m,m]]))return true;
    }
    for(let p=(m-1)&m;p;p=(p-1)&m)if(go([...a,{m:p,w},{m:m^p,w},...b],E,I,k,ns+1,nm,[...h,['split',i,p,m^p]]))return true;
   }
   if(nm<D/2&&i+1<A.length){let z=A[i+1];
    if(z.m===m){if(go([...a,{m,w:add(w,z.w)},...A.slice(i+2)],E,I,k,ns,nm+1,[...h,['merge',i,m,m]]))return true}
    else if(!(m&z.m)){if(go([...a,{m:m|z.m,w},...A.slice(i+2)],[...E,sub(w,z.w)],I,k,ns,nm+1,[...h,['merge',i,m,z.m]]))return true}
   }
  }
  return false;
 }
 let U=vec(0);U[1]=1;go([{m:5,w:U},{m:6,w:vec(1)}],[],[sub(U,vec(1))],1,0,0,[]);return {count,target,feas,types:[...types]};
}

console.log(JSON.stringify(scan(8)));
console.log(JSON.stringify(scan(10)));
```

The first successful history at ten, written [operation, zero-based lane index, two masks] is
```
split 0 5 5
split 0 4 1
split 2 4 1
merge 1 1 4
merge 2 1 6
split 2 2 5
merge 1 5 2
split 1 2 5
merge 0 4 2
merge 1 5 5
```
At U=2, choose the weight 1 at the first split. All subsequent ordinary splits are equal-weight mask partitions, and the final same-mask merge joins two unit weights. This gives the three-word certificate. Boundary independence follows as above. **A universal finite complexity diagram** follows: for any fixed vertex budget, taking the union over all finite mask histories yields a finite union of rational points and open rational intervals of allowed ratios. Thus irrational ratios (if they ever occur) lie in an open interval, not an isolated exceptional scale. This does not assert that those intervals must eventually occur.

## Archive crossings

* [Positive linear carry chart: cross-partition midpoint classification](https://github.com/eliottcassidy2000/math/commit/019a2fddd50b73ef65e08c7da7a41dcafa57ac89) keeps the positive coefficients across a partition split, and derives a precise ratio constraint from the jointly marked coefficients. Here the analogous all-real constraint is the isolated ratio 2.
* [Aligned rational slopes on finite reverse graphs](https://github.com/eliottcassidy2000/math/commit/b877d45a1e1e5fd7804590aaff7c81c8b3e81639) keeps real boundedness and the exact rational chart together, rather than truncating denominators without proof. The new symbolic frontier has no denominator cutoff at all.
* [Positive normalized theta bank](https://github.com/eliottcassidy2000/math/commit/689aeada86746b4974f10f832b2fcc629cf0d87f) separates exact finite read count from precision constraints. Here the exact ten-site budget forces a rational geometric height ratio from arbitrary precision inputs.

In #151, the analogous target is to replace a discretized receiver enumeration by a feasibility system retaining the common physical labels. The present theorem is a finite weighted balance result, not an open Erdős proof.
