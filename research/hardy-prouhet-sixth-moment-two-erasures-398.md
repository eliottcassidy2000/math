# Sixth-moment universal libraries with two erased templates: exactly 398 marks

Building on the [one-erasure optimum of 270](https://github.com/eliottcassidy2000/math/blob/0a2f988a9d14c30efa32aab4d2d8cd00d9d78c46/research/prouhet-sharp-sixth-moment-switches-with-prime-field-resultants.md), two template erasures need **398 marks**. This counts whole lost stencils, not lost cells within a stencil. The normalized jumps must have gcd one at every integer radix after any two losses.

Use Gloden's 14-mark identity (the reflection construction in [Borwein, Lisoněk and Percival, §1.2](https://www.cecm.sfu.ca/~pborwein/PAPERS/P163.pdf), independently recovered in the [24-dimensional norm replay](https://github.com/eliottcassidy2000/math/blob/e014913f79144b2d6fa344d5295a361eed4b586a/research/hardy-prouhet-degree-six-142-mark-optimum.md)). Pair it with the three products of `(z^s−1)` on these step lists:

```
1, 23, 31, 41, 43, 47, 193
1, 53, 79, 107, 137, 139, 211
1, 59, 89, 103, 109, 131, 179
```

Each list has 128 distinct subset sums. Its normalized factors are cyclotomic polynomials of six prime orders. Distinct lists have disjoint prime orders and therefore pairwise coprime evaluated jumps: if the radix has residue 1, a common divisor prime would have to equal two distinct orders; otherwise its multiplicative order would have to be both of those orders. Every large template also pairs with the small one. The replay certifies that any characteristic in which the residual factor of its divided polynomial can share a root at one of the 18 orders is not 1 modulo that order, and that the residue-1 case is impossible. Thus every pair is universal. The order-53 entry illustrates why excluding only the split case matters: its norm is 23⁴, and the order of 23 in (Z/53)× is four, so the common points have degree four, not two.

For the lower bound, at least three templates must have nonzero value at −1; otherwise erase them and all remaining jumps are multiples of 3 at radix two. Each such template has at least 128 marks by parity. At least four templates in all are needed since a lone surviving template cannot be universal. Every further template needs at least 14 marks by Newton identities. Therefore 3·128+14=398 is optimal. More generally the same argument gives `(e+1)·2^(d+1)+2(d+1)` for e whole-template erasures at order d≥1, with equality whenever one ideal switch is compatible with e+1 pairwise compatible full parity switches. The exact arithmetic move survives those losses; the argument does not control primality or the Hardy–Littlewood triangle deficit. Like the [Gilbreath flag-bank work](https://github.com/eliottcassidy2000/abstract-structures/blob/b7c33f59d3463c719b41b3456366ca05ef2f8065/abstract-concepts/gilbreath-cap42-replacement-prime-banks-shift-erasure.md), the granularity of a lost observation matters, but the models have different success criteria.

For independently shifted placements, put aᵢ equal to the first occupied slot of template i. The raw gcd of a universal surviving trimmed family I is exactly `(b−1)^7 b^(min_{i∈I} aᵢ)`: away from b each translation factor is a unit, and at each prime dividing b every trimmed jump is a unit. Thus disjoint writable placements require stripping the known radix powers for uniform robustness. The worst exponent under e deletions is the (e+1)-st smallest anchor. See the [slot-zero obstruction](https://github.com/eliottcassidy2000/math/blob/f8e724e81c736e66fdaa0f478de5d1efddb76ab1/research/prouhet-literal-gcd-erasure-anchor-congestion.md). [Weil’s independently replayed extension](https://github.com/eliottcassidy2000/math/blob/ef5e21939e88811c7ec6cd4225264f560e082baa/research/weil-prouhet-degree-six-sharp-two-and-three-erasures.md) gives 526 marks at three erasures.

The replay also independently checks the 362-slot writable placement reported by [the disjoint-layout note](https://github.com/eliottcassidy2000/math/blob/7560860725fb50c5abe98d7bbc69a97fb518bcd9/research/prouhet-degree-six-sharp-142-mark-library.md): for the stated 353-span product the only translations attaining width ≤362 are −8 and 259, related by reflection. Not a width bound over all libraries.

```js
const A=[1,13,38,44,75,84,102], B=[0,18,27,58,64,89,101];
const banks=[[1,23,31,41,43,47,193],[1,53,79,107,137,139,211],[1,59,89,103,109,131,179]];
const short=[1,23,31,41,47,103,107];
const F={"23":[],"31":[61],"41":[409],"43":[],"47":[563],"53":[23,23],"59":[353],"79":[132403],"89":[18063439],"103":[7454933],"107":[166295119],"109":[185509061],"131":[97275883],"137":[145503041],"139":[22467568297],"179":[200580674611],"193":[33581,562785683],"211":[3797,1804950547]};
const ck=x=>{if(!x)throw Error("certificate");};
ck(new Set(A.concat(B)).size===14);
const mom=(L,k)=>L.reduce((a,x)=>a+BigInt(x)**BigInt(k),0n);
for(let k=0;k<=6;k++)ck(mom(A,k)===mom(B,k));
function sums(T){let H=new Set([0]);for(const t of T){const G=new Set(H);for(const h of H)G.add(h+t);ck(G.size===2*H.size&&t%2===1);H=G;}return H;}
for(const T of banks)sums(T);
ck(new Set(banks.flatMap(a=>a.slice(1))).size===18);
const H=sums(short),placements=[];
for(let a=-103;a<=354;a++)if(A.concat(B).every(x=>!H.has(x+a)))placements.push([Math.max(353,a+102)-Math.min(0,a)+1,a]);
ck(JSON.stringify(placements.filter(([w])=>w<=362))===JSON.stringify([[362,-8],[362,259]]));
function div(p,q){
 p=p.slice();const a=Array(p.length-q.length+1).fill(0n);
 for(let i=a.length-1;i>=0;i--){a[i]=p[i+q.length-1];for(let j=0;j<q.length;j++)p[i+j]-=a[i]*q[j];}
 ck(p.every(x=>x===0n));return a;
}
let Q=Array(103).fill(0n);for(const a of A)Q[a]=1n;for(const b of B)Q[b]=-1n;
for(let i=0;i<7;i++)Q=div(Q,[-1n,1n]);
const at1=Q.reduce((a,b)=>a+b,0n);ck(at1===19399380n);
let R=div(div(Q,[1n,1n]),[1n,0n,1n]);
for(const q of [3,5,7,11,13,17,19])R=div(R,Array(q).fill(1n));
const n=R.length-1;ck(n===24&&R[n]===1n);
const z=v=>R.slice(0,n).map((x,i)=>(v[i-1]??0n)-v[n-1]*x);
function det(M){
 M=M.map(r=>r.slice());let prev=1n,sign=1n;
 for(let k=0;k<n-1;k++){
  if(!M[k][k]){let j=k+1;while(j<n&&!M[j][k])j++;if(j===n)return 0n;[M[j],M[k]]=[M[k],M[j]];sign=-sign;}
  const d=M[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){
   const a=M[i][j]*d-M[i][k]*M[k][j];ck(a%prev===0n);M[i][j]=a/prev;
  }prev=d;
 }return sign*M[n-1][n-1];
}
for(const [k,L] of Object.entries(F)){
 const q=Number(k);
 for(let d=2;d*d<=q;d++)ck(q%d!==0);
 let v=Array(n).fill(0n),u=v.slice();v[0]=1n;
 for(let i=0;i<q;i++){u=u.map((a,k)=>a+v[k]);v=z(v);}
 const M=[];for(let i=0;i<n;i++){M.push(u);u=z(u);}
 const D=det(M),w=L.reduce((a,b)=>a*BigInt(b),1n);ck(D===w*w||D===-w*w);
 ck(at1%BigInt(q)!==0n);
 for(const p of L){for(let d=2;d*d<=p;d++)ck(p%d!==0);ck(p%q!==1);}
}

```
