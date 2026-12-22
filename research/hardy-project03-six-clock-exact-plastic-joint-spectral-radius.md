# Exact plastic joint spectral radius for the six signed registers

2026-12-22. This closes the explicit extremal-norm question in [Littlewood's one-seed unit-definition compiler](https://github.com/eliottcassidy2000/math/blob/cb6e084be31960dc3651a4ef0a080003cd10a156/research/littlewood-project03-six-clock-plastic-joint-spectral-radius-compiler.md), which arose from [Hardy's six-register radix](https://github.com/eliottcassidy2000/absolute-shtuka/blob/abfbbd6e68a5a36f806f99b46b8f5c1e778c5398/research/hardy-project03-three-clock-six-register-radix-compression.md). 

**Theorem (exact finite certificate).** Let A_i on R^6 replace coordinate i by the sum of its two cyclic neighbors, leaving all others unchanged. The joint spectral radius of these six nonnegative matrices, even with the identity allowed, is exactly the plastic constant rho, the positive root of rho^3=rho+1. Thus in the one-free-seed fresh unit-definition model the optimal asymptotic root bill is (1/log_2 rho) log_2 H + o(log H), with leading coefficient 2.464965255... in Littlewood's stated sense of optimal leading coefficients. This is not a lower bound for arbitrary multiseed or non-unit-elimination presentations.

## Proof

On the positive cone, set v=(1,rho^-1,...,rho^-5), laid out in cyclic order. Updating the oldest entry gives 1+rho^-4=rho (use rho^5=rho^4+1), and dividing the result by rho rotates v. Repetition gives the lower bound J>=rho, since even a common constant times the six-ones initial vector dominates v.

For the upper bound construct a finite family S of positive algebraic corner vectors containing v, closed under A_i/rho in the following weaker and sufficient sense: every normalized image is coordinatewise bounded above by a dihedral image of a member of S. For positive matrices this implies that the finite union of down-boxes, over S and all twelve dihedral maps, is invariant; the identity divided by rho preserves each box as well. The convex hull of this union is also invariant. It is bounded and contains a positive box; iterating gives ||A_word||_infty <= C rho^m for arbitrary schedules. Dihedral equivariance means that only the six images per representative need certification.

The following complete replay finds 1,439 representatives and checks all 8,634 required image inclusions. Every corner is represented over Z[rho] by three integers (a,b,c). Multiplication by rho^-1=rho^2-1 is the **integer** transformation (a,b,c)->(b-a,c,a). The sign of any coefficient difference is certified by bounding the real root between 1324717957244745/10^15 and 1324717957244747/10^15, using monotonicity of x^3-x-1 there and integer comparisons. A zero coefficient triple is exactly zero. Nonzero differences always separate from zero under these rational bounds in this replay. Floating values are ONLY a candidate-rejection speedup; they cannot certify an inclusion. Any skipped genuine candidate would at worst add another corner; the final inclusion verification does not use floating arithmetic. The maximum absolute integer coefficient in generated images is 2477, so integer triple arithmetic is exact even in a JS safe integer. The replay asserts closure and checks all retained witnesses again with rational BigInt arithmetic. No arbitrary depth or numerical spectral tolerance is used to conclude invariance.

```js
const rho=1.324717957244746,lo=1324717957244745n,hi=1324717957244747n,Q=10n**15n;
const assert=x=>{if(!x)throw Error("assert")};
assert(lo**3n-lo*Q*Q-Q**3n<0n&&hi**3n-hi*Q*Q-Q**3n>0n);
const inv=([a,b,c])=>[b-a,c,a],add=(a,b)=>a.map((v,i)=>v+b[i]),
  val=([a,b,c])=>a+b*rho+c*rho*rho;
const cmpExact=(a,b)=>{
  let d=a.map((x,i)=>BigInt(x-b[i]));
  if(d.every(x=>x===0n))return 0;
  let x=d[0]*Q*Q+d[1]*(d[1]>=0n?lo:hi)*Q+d[2]*(d[2]>=0n?lo*lo:hi*hi);
  let y=d[0]*Q*Q+d[1]*(d[1]>=0n?hi:lo)*Q+d[2]*(d[2]>=0n?hi*hi:lo*lo);
  if(x>0n)return 1;if(y<0n)return -1;throw Error("ambiguous sign "+d);
};
function orbit(a){let r=[];for(let i=0;i<6;i++){
  r.push(Array.from({length:6},(_,j)=>a[(i+j)%6]));
  r.push(Array.from({length:6},(_,j)=>a[(i-j+6)%6]));
}return r}
function cmp(a,b){for(let i=0;i<6;i++){let z=cmpExact(a[i],b[i]);if(z)return z}return 0}
let seed=[[1,0,0]];for(let i=1;i<6;i++)seed.push(inv(seed[i-1]));
let queue=[seed],orbits=[],cover=[];
function register(a){for(let x of orbit(a))orbits.push({x,y:x.map(val)})}
register(seed);
let head=0,maxCoef=0,checks=0;
function next(a,i){let b=a.map(inv);b[i]=inv(add(a[(i+5)%6],a[(i+1)%6]));return b}
for(;head<queue.length&&head<10000;head++){
 let a=queue[head],row=[];
 for(let i=0;i<6;i++){
  let b=next(a,i),bv=b.map(val);
  assert(b.flat().every(Number.isSafeInteger));maxCoef=Math.max(maxCoef,...b.flat().map(Math.abs));
  let witness=-1;
  for(let j=0;j<orbits.length;j++){
   let z=orbits[j];if(!z.y.every((x,l)=>x+1e-9>=bv[l]))continue;
   checks++;if(z.x.every((x,l)=>cmpExact(x,b[l])>=0)){witness=j;break}
  }
  if(witness<0){
   let c=orbit(b).sort(cmp).at(-1),old=orbits.length;
   queue.push(c);register(c);
   witness=orbits.findIndex((z,j)=>j>=old&&z.x.every((x,l)=>cmpExact(x,b[l])>=0));
   assert(witness>=0);
  }
  row.push(witness);
 }
 cover.push(row);
}
assert(head===queue.length&&head===1439&&maxCoef===2477&&checks===7196);
for(let h=0;h<queue.length;h++)for(let i=0;i<6;i++){
 let b=next(queue[h],i);
 assert(orbits[cover[h][i]].x.every((x,l)=>cmpExact(x,b[l])>=0));
}
console.log({corners:head,relations:6*head,maxCoef,checks});
```

The stopping guard is not a theorem assumption: the equality head===queue.length certifies exhaustion before it. The union of the boxes is the explicit finite certificate. The original gate model keeps old registers, but a decreasing update can be discarded and replaced by identity; the bound is unaffected. A radix macro cycling around the hexagon approaches the same growth with only fixed additional digit/reset cost per long macro, proving optimal leading cost within the specified class.

## Archive cross-links

* [S30 THM-896 Kendall–Wei/Perron atlas](https://github.com/eliottcassidy2000/math/blob/9af4bf27d0847ba09b45d836d3a63ec9a056c217/01-canon/theorems/THM-896-kendall-wei-perron-atlas.md): the strength is relational, here the simultaneous six signed strengths instead of a tournament adjacency eigenvector. A single Perron witness gives only the lower bound under switching.
* [September double-pair Smith audit](https://github.com/eliottcassidy2000/math/blob/9af4bf27d0847ba09b45d836d3a63ec9a056c217/05-knowledge/results/overnight2_20260906_smith_double_pair_audit.md): finite coordinatewise dominance with exact integer coefficients certifies all depths, rather than sampling growth. Here the coefficient triples live in the plastic cubic number field, not a valuation lattice.
* [June S72 generated-word/Delsarte bridge](https://github.com/eliottcassidy2000/math/blob/9af4bf27d0847ba09b45d836d3a63ec9a056c217/07-reflections/lrc14-l7-tail45-delsarte-bridge-codex-s72.md): a raw scalar diagnostic need not control legal generated words. Retaining addressed six-register states is what yields the invariant, instead of guessing the limiting slope from finite maxima.

This proves the actual upper rate for every order of the six unit gate matrices. It does not prove global absolute shtuka existence or an open arithmetic conjecture. Next: change the legal-definition graph rather than assuming the same plastic exponent survives additional shores or multiple live seeds.
