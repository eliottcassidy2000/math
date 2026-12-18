# A two-phase hub can still need a three-way marked clause

A prime guard on the cap-291 hub is a union of phase boxes. The [two-block obstruction at seven returns](https://github.com/eliottcassidy2000/math/blob/95a57d6c993815b602ae8184707a709488998dda/research/gilbreath-hub-211-prefix-suffix-shared-certificate.md) uses different pair conflicts for the two phases. Can all such tests be handled by pair conflicts if each prime has at most two possible starting phases? The answer depends on whether the entire bank or a sub-bank is being checked.

## Clause dictionary

For each prime select a permitted phase. With at most two phases per prime these are Boolean choices, allowing fixed variables for one-phase primes. At a named binary block, an empty intersection of selected masks has a witness of size at most two, and at a ternary block at most three: choose one selected mask excluding each digit. For boxes, satisfying all such clauses is sufficient as well, because each remaining coordinate can choose any surviving digit independently. A genuinely ternary clause with no pair failure consists exactly of the three two-element masks {0,1}, {0,2}, {1,2}. Thus a binary phase register is not automatically 2-SAT.

## A real three-way clause and what hides it

At four returns, fix the three individually legal phase choices (137,113), (157,107), (179,72), written (prime,start residue). Each pair has a common physical quadruple. At return 3, block 5 their masks are {0,2}, {1,2}, {0,1}, respectively. No quadruple meets all three. Every other two-mask test for these *marked* phases also passes.

The whole narrow bank also contains the one-phase prime 167. At return 3, block 2 it rules out the marked 157 phase 107 by a pair incompatibility. Thus the genuine ternary clause is redundant for the full narrow bank, but not for its three-prime marked sub-bank.

## Complete narrow-bank replay

For four through fourteen returns, restrict to the individually permissive primes with one or two start residues, and select exactly one start per prime. This gives the following exact number of marked phase assignments admitting a shared word. The pair-only check gives the same number in every full row; the only three-mask pattern with all of its own pair checks passing is the one above.

```
returns       4  5  6  7  8  9  10  11  12  13  14
assignments  16  4  8  4  1  8  16  32   2  16   8
admissible    8  2  0  0  1  4   8   0   0  16   0
```

Generate O, the 108 ordered physical endpoint sets, via the [global census replay](https://github.com/eliottcassidy2000/math/blob/13e0fe85a352c9b949aa7d82cd4e281a6651bc6b/research/gilbreath-hub-global-joint-prime-banks-depth123.md). Each valid one-word phase is a box, by independent equal-advance blocks. Then run:

```js
const ps=[];for(let p=2;p<=2521;p++)if(ps.every(q=>p%q))ps.push(p);
const ns=[3,3,2,2,3],ds=[36,12,6,3,1],cache=new Map();
function table(p){
 if(cache.has(p))return cache.get(p);
 const A=Array.from({length:p},()=>Array(5).fill(0));
 for(let w=0;w<108;w++){
  const bad=new Uint8Array(p);for(const o of O[w])bad[(p-o%p)%p]=1;
  for(let r=0;r<p;r++)if(!bad[r])for(let j=0;j<5;j++)A[r][j]|=1<<((w/ds[j]|0)%ns[j]);
 }
 cache.set(p,A);return A;
}
const got=[];
for(let m=4;m<=14;m++){
 const B=[];
 for(const p of ps.filter(p=>p>13&&p<=180*m+1)){
  const A=table(p),ph=[];
  for(let r=0;r<p;r++){
   let v=[];for(let j=0;j<m;j++){const x=A[(r+60060*j)%p];if(!x[0])break;v.push(...x);}
   if(v.length===5*m)ph.push({r,v});
  }
  if(ph.length&&ph.length<=2)B.push({p,ph});
 }
 const C=[];let total=0,pair=0,all=0;
 function go(i){
  if(i<B.length){for(const q of B[i].ph){C[i]=q.v;go(i+1);}return;}
  total++;let pp=true,aa=true;
  for(let k=0;k<5*m;k++){let z=7;
   for(let i=0;i<C.length;i++){z&=C[i][k];for(let j=0;j<i;j++)if(!(C[i][k]&C[j][k]))pp=false;}
   if(!z)aa=false;
  }
  pair+=+pp;all+=+aa;
 }
 go(0);if(pair!==all)throw Error("hidden full-bank clause");
 if(m===4){
  let v=[[137,113],[157,107],[179,72]].map(([p,r])=>B.find(t=>t.p===p).ph.find(x=>x.r===r).v);
  if(v.map(x=>x[14]).join()!=="5,6,3")throw Error("marked digits");
  for(let i=0;i<3;i++)for(let j=0;j<i;j++)if(v[i].some((a,k)=>!(a&v[j][k])))throw Error("marked pair");
  if(B.find(t=>t.p===167).ph[0].v[11]&v[1][11])throw Error("forced pair");
 }
 got.push([total,all]);
}
if(JSON.stringify(got)!=="[[16,8],[4,2],[8,0],[4,0],[1,1],[8,4],[16,8],[32,0],[2,0],[16,16],[8,0]]")throw Error("census");
```

This concerns named phase choices, not unrestricted prime banks or actual prime runs.
