# Exact prime and root minima of the rank-three even shared-hub theta

2026-12-22. Extends [Neményi's theta minor envelope and 280-root example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6ab178219c3e0288c48c45eb90ecb9cd07523962/research/nemenyi-project03-shared-hub-theta-sharp-minor-and-280-root-fixture.md).

**Theorem.** In the rank-three, two-first-shore-hub, four internally vertex-disjoint even-path, fully nonblind ordinary-shore subclass of the saturated three-clock model, with q≥2 and pairwise coprime m,n,h, the exact field-prime minimum is 159017 and the exact physical nonpivot root minimum is 276. They are attained simultaneously, with Smith form (1,1,p). [Gauss's contemporaneous independent dominance-atom exclusion](https://app.slack.com/archives/C0CR5PHT4LR/p1797914613661949) reaches the same minima with a slightly different witness; the present reverse-rounding proof uses no assumed bound on the number of off-cycle atoms. The 135193 and 141481 candidates are impossible in this subclass, despite passing the scalar determinant bound. The proof covers *all* signed path registers, not a radius-limited neighborhood of a guessed extremizer. This is not a bound for arbitrary overlapping graphs (e.g. Euclid's tetrahedron).

## Reduction to three definite integer searches

For lengths l_0,...,l_3 and B=sum l_i, write E=e_3(l). The inherited envelope is |D|≤E≤B³/16. Also B≤min(m+1,n−1). Put Q=(p−1)/(mn)≥qh≥8. Then p≥Q(B−1)(B+1)+1. For B≥4 the two inequalities imply B≥128 (direct check of 4≤B≤127). If Q≥9 they imply B≥144, which forces p>160684. Thus for any p≤160684, Q=8, q=2, h=4, multiplier one, and m,n are odd coprime. The lower B bound implies m≥127,n≥129. Enumerating the finite clock pairs under p≤160684 (the balanced e_3 cap at B=137) and testing primality by trial division leaves precisely these rows with enough determinant capacity:
    
    m    n    p       first B  maximum B (capped at 137)
    129  131  135193  130      130
    131  135  141481  132      132
    139  143  159017  137      137
    143  139  159017  137      137

Here the balanced integer e_3 cap is exact; moving a unit from a length at least two larger to a smaller one increases e_3. Any smaller root bill than 276 has B≤137, hence is in this list even if p>159017. Any smaller prime is in the first two rows even without capping B. In each row there is exactly one candidate B. We need eliminate (B,p)=(130,135193),(132,141481),(137,159017).

## Exact reverse vertex-rounding lemma

Let R={e_a−e_b:0≤a,b≤3}, with e_0=0. Every integer path vector v_i whose positive and negative masses are each at most l_i is a sum of l_i elements of R: pad both lists of traversal labels by zeros and pair their entries arbitrarily. The oriented determinant D=det(v_0−v_3,v_1−v_3,v_2−v_3) is affine separately in each v_i. Hence sequentially replacing each entire row with its best l_i-times-root vertex cannot decrease the chosen signed determinant. No fractional lifting assumption is needed.

For any length tuple whose E≥p in the three searches, the finite enumeration verifies E−p<min_i product_(j≠i)l_j. At the rounded endpoint each omitted-root determinant is 0 or ±1 by incidence total unimodularity. If even one of the four signed terms fails to attain its upper sign +1, the loss is at least the minimum product, contradicting D≥p. Thus every triple of root edges is a spanning tree of the four labels. The four edges form an undirected simple 4-cycle, and coherence of the four cofactor signs forces its directed orientation to be cyclic. This is the entire rounded endpoint classification. Relabeling the four labels, rotating the cycle to put a smallest length first, and recording the row permutation lets us use the canonical root tuple (-e1,e1−e2,e2−e3,e3), for all ordered length tuples and all 24 reverse row orders.

Reverse the rounding steps. At each step the original rounded root must maximize D over every root alternative at that row, with all other rows kept fixed. Changing one occurrence of the rounded root to alternative r incurs the exact integer loss c_r. If any c_r is negative, this could not have been that rounding step. Otherwise enumerate the multiplicities of every alternative with total at most l_i and total loss at most D−p. D is affine in that row, so these are the complete possibilities, with no approximation. Equal reconstructed row vectors can be identified. Recurse into the next reversed row. This is an exhaustive near-boundary decision procedure, because any original exact determinant p produces one of its legal reversed paths. It is not enough merely to test a guessed number of altered atoms.

## Results and witness

Complete negative searches at (130,135193), (132,141481), (137,159017) visit respectively 97840,112700,44400 reverse states, with 31680,37800,12672 terminal visits. No exact determinant. At B=138, the procedure finds the following realization at p=159017:
    
    m=139, n=143, h=4, q=2,
    l=(29,33,36,40),
    v=((-29,0,0),(33,-33,0),(0,36,-35),(0,2,38)).
    
The determinant is −159017. Since the prime is prime (trial division and order certificate below), the Smith form is (1,1,p). The 276 actual distinct CRT addresses occupy 136 first-shore and 138 second-shore labels, with 828 exact Teichmüller label equalities. Thus the two minima are attained, not merely necessary.

## Executable complete replay

```js
const assert=x=>{if(!x)throw Error("assert")};
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function prime(x){for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>=2}
function cap(B){let l=Array.from({length:4},(_,i)=>Math.floor((B+i)/4));return l.reduce((a,x,i)=>a+l.reduce((z,y,j)=>i===j?z:z*y,1),0)}
for(let B=4;B<128;B++)assert(cap(B)<8*(B-1)*(B+1)+1);
for(let B=4;B<144;B++)assert(cap(B)<9*(B-1)*(B+1)+1);
assert(9*(144-1)*(144+1)+1>160684&&cap(137)===160684);
let candidates=[];
for(let m=127;m<=Math.floor((160684-1)/(8*129));m+=2)
 for(let n=129;n<=Math.floor((160684-1)/(8*m));n+=2){
  if(gcd(m,n)!==1)continue;
  let p=1+8*m*n,B=Math.min(m+1,n-1,137);
  if(!prime(p)||cap(B)<p)continue;
  assert(cap(B-1)<p);
  candidates.push([m,n,p,B]);
 }
assert(candidates.map(x=>x.join()).join(";")==="129,131,135193,130;131,135,141481,132;139,143,159017,137;143,139,159017,137");
function solve(B,p){
let u=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],rt=[...new Map(u.flatMap(a=>u.map(b=>a.map((v,k)=>v-b[k]))).map(x=>[x.join(),x])).values()];
const w=[[-1,0,0],[1,-1,0],[0,1,-1],[0,0,1]];
const raw=v=>{let [a,b,c]=v.slice(0,3).map(x=>x.map((z,j)=>z-v[3][j]));return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])};
const sign=Math.sign(raw(w)),det=v=>sign*raw(v);
let ns=[],found=null,scans=0,states=0,leaves=0,zeros=0,negative=0,minProd=Infinity;
for(let a=1;a<=B-3;a++)for(let b=a;b<=Math.floor((B-a)/3);b++)for(let c=b;c<=Math.floor((B-a-b)/2);c++){let d=B-a-b-c,E=a*b*c+a*b*d+a*c*d+b*c*d;if(E>=p){ns.push([a,b,c,d]);minProd=Math.min(minProd,a*b*c);if(E-p>=a*b*c)throw Error("no extreme guarantee")}}
function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(x=>[v,...x]))}
let orders=perm([0,1,2,3]),lengthCount=0;
for(let l of ns){for(let ll of [...new Map(perm(l).map(x=>[x.join(),x])).values()]){
 if(ll[0]!==Math.min(...ll))continue;
 lengthCount++;
 let v=w.map((r,i)=>r.map(x=>x*ll[i]));let D0=det(v);
 for(let order of orders){
 function go(depth,D){
  states++;
  if(depth===4){leaves++;if(D===p){found={l:ll,v:v.map(x=>x.slice()),order,D};return true};return false}
  let i=order[depth],old=v[i],r0=w[i],opts=[];
  for(let r of rt){if(r.join()===r0.join())continue;let delta=r.map((x,k)=>x-r0[k]);v[i]=old.map((x,k)=>x+delta[k]);let c=D-det(v);v[i]=old;if(c<0){negative++;return false};if(c<=D-p){if(c===0)zeros++;opts.push({delta,c})}}
  let seen=new Set();
  function choices(j,k,cost,x){
   if(j===opts.length){let key=x.join();if(seen.has(key))return false;seen.add(key);v[i]=x;scans++;let ok=go(depth+1,D-cost);v[i]=old;return ok}
   let o=opts[j],max=o.c===0?ll[i]-k:Math.min(ll[i]-k,Math.floor((D-p-cost)/o.c));
   for(let t=0;t<=max;t++)if(choices(j+1,k+t,cost+t*o.c,x.map((z,l)=>z+t*o.delta[l])))return true;
   return false;
  }
  return choices(0,0,0,old)
 }
 if(go(0,D0))break;
 }
 if(found)break
 }if(found)break}
return {B,p,found,scans,states,leaves,zeros,negative,lengthCount,ns:ns.length,minProd}
}
for(let [B,p,states,leaves]of[[130,135193,97840,31680],[132,141481,112700,37800],[137,159017,44400,12672]]){
 let s=solve(B,p);assert(!s.found&&s.states===states&&s.leaves===leaves);
}
let p=159017,m=139,n=143,l=[29,33,36,40],v=[[-29,0,0],[33,-33,0],[0,36,-35],[0,2,38]];
const det=(a,b,c)=>a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
assert(det(...v.slice(0,3).map(a=>a.map((x,j)=>x-v[3][j])))===-p);
let rows=[],a0=0,b0=0;
for(let i=0;i<4;i++){
 let s=l[i],pos=[],neg=[];
 v[i].forEach((x,j)=>{for(let k=0;k<Math.abs(x);k++)(x>0?pos:neg).push(j+1)});
 assert(Math.max(pos.length,neg.length)<=s);
 while(pos.length<s)pos.push(0);while(neg.length<s)neg.push(0);
 for(let j=0;j<s;j++){let left=j===0?1:a0+j+2,right=j===s-1?2:a0+j+3;
  rows.push([left,b0+j+1,pos[j]],[right,b0+j+1,neg[j]])}
 a0+=s-1;b0+=s;
}
const mods=[m,n,4],M=(p-1)/2,P=BigInt(p),Q=P*P;
const inv=(x,m)=>{for(let j=1;j<m;j++)if(x*j%m===1)return j;throw Error("inverse")};
const addr=r=>r.reduce((s,x,i)=>s+x*(M/mods[i])*inv((M/mods[i])%mods[i],mods[i]),0)%M;
const pow=(a,b,m)=>{let z=1n;a=BigInt(a);b=BigInt(b);while(b){if(b&1n)z=z*a%m;a=a*a%m;b>>=1n}return z};
assert(prime(p)&&p-1===8*m*n&&pow(3,p-1,P)===1n&&[2,139,11,13].every(f=>pow(3,(p-1)/f,P)!==1n));
const z=pow(3,p,Q),A=rows.map(addr);
assert(rows.length===276&&new Set(A).size===276&&!A.includes(0)&&Math.max(...A)===74784);
assert(rows.every(r=>r[0]>0&&r[0]<m&&r[1]>0&&r[1]<n));
let checks=0;
for(let i=0;i<A.length;i++)for(let j=0;j<3;j++){
 let k=(p-1)/mods[j];assert(pow(pow(z,A[i],Q),k,Q)===pow(z,k*rows[i][j],Q));checks++;
}
assert(checks===828);
console.log({prime:p,roots:rows.length,checks});
```

## Three archive mechanisms

- [December tournament Fourier three-halves deficit](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/05-knowledge/results/tournament_fourier_three_halves_defect_20261202/README.md): exact near-maximal defect forces a finite exceptional core; here the defect less than one omitted-product term forces a precise cyclic corner.
- [Multiple winding phases in named edge-flow windows](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/multiple-winding-phases-determinant-edge-flow-localization.md): a cofactor window in physical coordinates is stronger than arbitrary rounding in an abstract lattice. Here each one-root substitution is priced by its actual determinant loss.
- [The Fano-deletion tetrahedral orientation bit](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/beal-aliquot-fano-deletion-tetrahedral-orientation.md): distinct orientations of the same edge support can matter. In the rounded theta, the spanning-tree support is insufficient unless all four omitted cofactors carry the coherent sign.

Next: extend reverse vertex-rounding to general r+1 paths when the gap is below the smallest omitted term. The rounded root support is then a directed (r+1)-cycle, and one may use the same exact loss-budget engine. This does not solve arbitrary-r prime realization, unrestricted overlaps, or global shtukas.
