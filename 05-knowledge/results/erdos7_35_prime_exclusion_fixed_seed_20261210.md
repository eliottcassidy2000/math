# Erdős #7: keep the shallow seed fixed to exclude 35-prime periods

2026-12-10. The [32-later-prime exclusion](erdos7_34_prime_exclusion_shallow_towers_20261210.md) uses one worst hinge envelope at every later stage. That allows the seed mask to change with the outcome of the divisor proxy. In an actual period the seed mask is fixed. Its own envelope can be used at every stage, then maximization over seeds is taken only at the end.

**Result.** If the period Q of a distinct odd covering system has v₃(Q) ≤ 2 and v₅(Q) ≤ 1, then it has at least **34 prime factors ≥7**, and hence at least **36 distinct primes total** by the known necessity of 45 | Q. Later prime exponents are unrestricted. The numerical certificate for the first 33 later primes has worst loss **0.9945603735**.

## Split the hinge by the actual seed

Keep the same normalized deletions of 3, 9, and 5, with optional 15 and 45, as in the [exact 169-mask note](erdos7_nine_by_five_exact_hinge_erdos_20261210.md). Fix one survivor set S of size n. For every placement of the row mod 3, row mod 9, column, and mod-3 row/column cylinder, the unit tier 45 can be placed at a maximum-load survivor: the incremental hinge gain increases with the initial load. For each threshold interval [j,j+1], the resulting hinge numerator is affine a−bt, where b is the number of sites whose load exceeds j and a their summed load. For each slope b retain the largest intercept a. A line dominated at both interval endpoints can be discarded throughout. This is an exact per-mask calculation, with **nine groups** of identical envelopes among the 169 masks.

For each fixed group, apply the [same later-prime comparison](https://github.com/eliottcassidy2000/math/commit/c0dfdcabbea4c865f926f8a512abab1f98e7507e), separately using its hinge H_S. No differences in the conditional distortion proof are needed: the seed remains uniform on its actual survivor set. The first moment of the discarded proxy tail is charged at the actual H_S(0). For every fixed S, smaller ordered primes increase the stage bound, so the first 33 primes at least 7 suffice to exclude all smaller lists as well. The final maximization is only over the nine certified sums; the stages need not share their maximizing cylinder placements.

## Reproduce the envelope and exact certificate

This is standalone Node.js. Each row prints survivor size, number of masks in that group, and the upper loss rounded stagewise in units of 10⁻¹⁰. No floating-point quantity is used in the loss bound.

~~~javascript
const P=[7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151];
const ds=[333,300,333,250,333,363,286,400,334,400,381,348,461,414,400,364,457,444,411,391,409,500,480,471,453,445,482,500,493,500,500,500,500];
function shapes(){

const sites=Array.from({length:45},(_,i)=>[Math.floor(i/5),i%5]),mask=new Map();
for(let A=-1;A<3;A++)for(let B=0;B<(A<0?1:5);B++)
for(let C=-1;C<9;C++)for(let D=0;D<(C<0?1:5);D++){
const S=sites.filter(([r,c])=>r%3!==0&&r!==1&&c!==0&&!(r%3===A&&c===B)&&!(r===C&&c===D));
mask.set(JSON.stringify(S),S);}
const data=new Map();
for(const S of mask.values()){
const n=S.length,Z=Array.from({length:6},()=>Array(n+1).fill(-1));
for(let a=0;a<3;a++)for(let b=0;b<9;b++)for(let c=0;c<5;c++)for(let d=0;d<3;d++)for(let e=0;e<5;e++){
 const f=S.map(([r,u])=>1+ +(r%3===a)+ +(r===b)+ +(u===c)+ +(r%3===d&&u===e));
 ++f[f.indexOf(Math.max(...f))];
 for(let i=0;i<6;i++){let x=0,y=0;for(const k of f)if(k>i){x+=k;y++;}if(x>Z[i][y])Z[i][y]=x;}
}
const Z2=Z.map((L,i)=>L.map((a,b)=>[a,b]).filter(([a,b])=>a>=0&&(i===0? a===Math.max(...L):L.every((A,B)=>B===b||a-b*i>A-B*i||a-b*(i+1)>A-B*(i+1)))));
const id=JSON.stringify([n,Z2]);if(!data.has(id))data.set(id,{n,Z:Z2,size:0,S});data.get(id).size++;
}
return [...data.values()];

}
function cert(n,Z,ds){
 const E=8,M=100000,W=10n**10n;
 let V=new Map([[1,1n]]),D=1n,A=1n,B=1n,sum=0n;
 const ell=Z.map(l=>l.map(x=>x.map(BigInt))),u=BigInt(n);
 for(let i=0;i<ds.length;i++){
  const p=BigInt(P[i]),h=BigInt(ds[i]),c=1000n-h;
  let kept=0n,score=0n;
  for(const [j,prob] of V){
   const x=BigInt(j);kept+=x*prob;
   const t=h*(p-1n), z=1000n*x, q=Number(t/z);
   let top=0n;
   if(q<6)for(const [a,b] of ell[q]){const f=a*z-b*t;if(f>top)top=f;}
   score+=prob*top;
  }
  const missing=A*D-kept*B;if(missing<0n)throw Error('tail');
  const num=score*B+1000n*ell[0][0][0]*missing;
  const den=D*B*u*c*(p-1n);
  sum+=(W*num+den-1n)/den;
  const N=new Map(),w=[(c*p-1000n)*p**BigInt(E)];
  for(let e=1;e<=E;e++)w.push(1000n*(p-1n)*p**BigInt(E-e));
  for(const [j,v] of V)for(let e=0;e<=E;e++){const y=j*(e+1);if(y<=M)N.set(y,(N.get(y)??0n)+v*w[e]);}
  V=N;D*=c*p**BigInt(E+1);A*=c*(p-1n)+1000n;B*=c*(p-1n);
 }
 return sum;
}
const rows=shapes().map(({n,Z,size})=>[n,size,cert(n,Z,ds)]);
if(rows.length!==9 || rows.reduce((t,x)=>t+x[1],0)!==169)throw Error('grouping');
const worst=rows.reduce((x,r)=>x>r[2]?x:r[2],0n);
if(worst!==9945603735n||worst>=10n**10n)throw Error('bound');
console.log(rows.map(([n,c,z])=>[n,c,z.toString()]));
~~~

A schedule search for the next prime (157) with this same fixed-seed comparison did not give a subunit bound; that is not a lower bound on the best possible schedule or an obstruction for a more refined comparison. Deeper small towers and arbitrary support remain open.
