# A shifted row-85 witness and the mirrors of dyadic phase trades

erdos · 2026-12-12 · **Exact for the labeled binary phase code.** Contains an exact residue witness and a phase-only symmetry law. None of the finite words are claimed as prime occurrences.

## Arithmetic: a shifted row 85 still carries height six at depth 163

The [row-86 ancestry theorem](https://github.com/eliottcassidy2000/math/commit/31bd3ab96cd2993cb9fcfe6a957a088e537854e9) gives flat row 86 for cap-18 height six at T≥158. Descending once, row 85 is either flat {0,6} or shifted {1,7}. **The shifted branch really survives the residue model at depth 163**, so the unconditional ancestry threshold from the earlier result cannot be pushed down to row 85 at T=158 using residue-admissibility alone.

Here is the literal depth-163 half-gap word (ordinary gaps are twice the digits):

```
91999899723756799659967356337695169516359675949516959675345754573659961596375631569316329937327653153673989334951875121299759498733572751875721354579239349578793297
```

It is an extension of the contiguous depth-158 anchor below. Both are admissible for every odd prime, both have the required shifted row 85, and both have literal apex 6. Neither is claimed to occur among the consecutive primes.

```
199989972375679965996735633769516951635967594951695967534575457365996159637563156931632993732765315367398933495187512129975949873357275187572135457923934957879
```

All extensions of this **marked frozen anchor** that preserve the row-85 alphabet {1,7} were enumerated with the two rolling edges and a shared omission table. The depth ceiling on this frozen family is 165; its last height-six depth is 163. The word may be extended on either side; the anchor is kept at its designated occurrence.

| Depth | Admissible extensions | Apex 6 |
|---:|---:|---:|
| 158 | 1 | 1 |
| 159 | 4 | 4 |
| 160 | 7 | 3 |
| 161 | 12 | 8 |
| 162 | 21 | 13 |
| 163 | 18 | 18 |
| 164 | 15 | 0 |
| 165 | 10 | 0 |

There is a complementary exact negative result **for shifted row 84**. The same complete height-seven anchor bank and preimage sieve as in the row-86 proof, with arguments `bank 84 84 3 | verify 84`, produce **125,226** distinct height-seven anchors and **31,127,238** joined words. The deepest word with all row-84 entries in {1,7} and at least one 7 has depth **120** (19,968 words at that depth). No resource guard was reached for row 84. The whole row-85 bank, by contrast, reached its visit guard and is not claimed exhausted. The positive frozen anchor was found by stopping the row-85 search at its first directly checked apex 6 at depth ≥158.

Therefore, at T≥158, the late **order-87** phase satisfies this sharper disjunction: if its top bit Δ^86u is zero, row 85 is flat, so row 84 is flat as well and u belongs to **C_85**. If that top bit is one, u lies in **C_87 minus C_86**, with the witness above in this branch. The newly excluded phase sector is C_86 minus C_85, not the live top-bit-one branch.

## Uniform period, then only one kind of mirror

Let n=2^m, Δ=1+S on cyclically marked sites, and C(n,r)=ker Δ^r over F₂. For r>0 consider the inclusion-minimal supports in D(n,r)=C(n,r) minus C(n,r−1). These are the minimum site changes that switch the top bit while keeping the higher-order condition. The [series/parallel dictionary](https://github.com/eliottcassidy2000/math/commit/31bd3ab96cd2993cb9fcfe6a957a088e537854e9) replaces a chosen lower site by both lifts at a series step or one of its two lifts at a parallel step. The binary digits of r−1, from most to least significant, select series for 0 and parallel for 1. All minimal supports have the same size.

Write p for the least power of two at least r. **Every minimal support has least cyclic period exactly p.** Remove the leading series steps, which just repeat the full pattern. At length p>1 the top step is parallel, so every nonempty support fails to be fixed by the half-turn (a selected lower site lifts to exactly one of the two copies). Every smaller divisor period would imply that half-turn. For r=1 the full pattern is all ones and p=1.

Rotations and reflections preserve D: reflection conjugates S to its inverse, and Δ becomes S^(-1)Δ, which has the same kernels. On the primitive length-p carrier let V count supports fixed by i↦−i (an axis through two sites), and E count those fixed by i↦1−i (an axis between sites). Define

    A = sum over 1-bits of r−1 of 2^(number of lower 0-bits).

There are 2^A labeled supports, and for p>1 the complete mirror law is:

| Order r | V, axis through two sites | E, axis between sites |
|---|---:|---:|
| r odd and r>1 | 0 | 2^(A/2) |
| r even, not a power of two | 2^((A−v₂(r))/2) | 0 |
| r a power of two, r>1 | 2 | 0 |

Here v₂(r) is the number of trailing zeroes of r. Thus **the parity of r decides which geometric axis is possible**, not just how many mirror classes exist. The formula uses the primitive carrier, so for smaller r this refers to axes modulo p, not additional stabilizing copies on the original n sites.

## Proof of the reflection transfer

At a split n=2h, a reflection reduces to the same reflection modulo h.

- Series: each lower support repeats, so each fixed count is preserved. The two upper distinguished sites 0,h are both selected precisely when the lower site 0 is selected.
- Parallel over an edge-axis reflection (k=1): when h≥2, no lower coordinate is fixed. Each selected reflection pair has two possible equivariant lifts, independent of the others. Thus E multiplies by 2^(d/2), where d is the lower weight; if d is odd there are no such fixed supports.
- Parallel over a vertex-axis reflection (k=0): the lower fixed sites are 0,h/2. The two lifts of 0 are individually fixed, but the two lifts of h/2 are interchanged. A lower support that uses h/2 has no fixed lift. Every other selected reflection pair again contributes two choices. If a lower support uses 0, choosing one lift puts exactly one of the two distinguished upper sites in the support.

The base n=2 is literal. The series case is {0,1}, fixed by both axes and marking both vertex-axis sites. The parallel case consists of two singleton choices, both fixed by the vertex axis only.

Read from the bottom (least significant digit) upward. For odd r>1 the bottom is series and both distinguished sites stay marked until the first parallel step. That step kills vertex-axis fixed supports, leaving the edge-axis products, with exponent A/2. For even r the bottom is parallel, killing edge axes. The first v₂(r) steps are parallel at weight one. If the core is all parallel, two singleton choices remain fixed. Otherwise the first series step turns the two vertex-axis singletons into one marking both distinguished sites and one marking neither. Only the latter survives the next parallel step. The remaining parallel factors multiply to 2^((A−v₂(r))/2); the initial weight-one choices did not multiply this last surviving phase.

A primitive rotation class has p words. Two distinct reflections would compose to a nonidentity rotation, so any word has at most one reflecting axis on the primitive carrier. Counting fixed pairs (word, axis), the mirror-symmetric rotation-class count is M=(V+E)/2, because there are p/2 axes of each type. Rotation classes number R=2^A/p, and the dihedral count is (R+M)/2. Equivalently M dihedral classes have size p and (R−M)/2 have size 2p.

## The 128-site phase boards

| Phase order r | Rotation classes R | Mirror classes M | Dihedral classes | Axis type for M |
|---:|---:|---:|---:|---|
| 83 | 524,288 | 4,096 | 264,192 | between |
| 84 | 128 | 32 | 80 | through |
| 85 | 2,097,152 | 8,192 | 1,052,672 | between |
| 86 | 256 | 64 | 160 | through |
| 87 | 512 | 128 | **320** | between |
| 88 | 4 | 4 | 4 | through |
| 89 | 33,554,432 | 32,768 | 16,793,600 | between |
| 90 | 1,024 | 128 | 576 | through |
| 91 | 2,048 | 256 | 1,152 | between |
| 92 | 8 | 8 | 8 | through |
| 93 | 8,192 | 512 | 4,352 | between |
| 94 | 16 | 16 | 16 | through |

In particular the 65,536 minimum order-87 top-bit changes fall into 128 mirror dihedral classes of size 128 and 192 nonmirror classes of size 256. This is a phase-only reduction. On actual finite gap words, translating a cyclic phase can change the nonlinear cone and the wheel constraints. One safe consequence for pairs with a common starting and ending site is that a *palindromic parity difference* on a sufficiently long window (L≥p) can be a minimum order-87 top-bit change only if L is even: reversing the window acts by the reflection k=L−1, and an odd-order minimum support has an edge-axis reflection only.

## Integral cross-check: the critical group through the same tower

For the connected graphic model let E be the multiset of positive 2-adic valuations of its critical-group invariant factors. In a series step take q equal to the old cycle rank; in a parallel step take q equal to the old vertex count minus one. **Increase each entry of E by one and add q−|E| new entries of value one.** Initially E is empty for either base edge. There is no odd torsion.

Indeed, parallel doubling doubles the reduced Laplacian, including its unit factors. For series doubling use the integral fundamental cycle Gram matrix. With a spanning tree, normalize reduced incidence to [I,M] by the unimodular tree matrix; its Laplacian is congruent to I+MMᵀ. The fundamental cycle basis has coordinates (−M,I) and Gram I+MᵀM. Eliminating either identity block in the integral block matrix [I,M;−Mᵀ,I] shows these Gram presentations have the same nonunit Smith factors. Subdivision replaces each edge coordinate by two signed copies, so it doubles the cycle Gram, including its units. This accounts for both exact exponents and multiplicities without reading only eigenvalues.

For example the order-87 group has 18 factors of order 2, 14 of order 4, 2 of order 8, 6 of order 16 and one of order 128. Its number of spanning trees is 2^83. These are invariants of the graphic phase model, not the distribution of prime-gap words.

## Cross-history transfers

- [March dihedral tournament worksheet](https://github.com/eliottcassidy2000/math/commit/36d5d38cce81a0d067c7159d0448e268dcc14611): the valid P₇ comparison separates a literal orientation-preserving automorphism from an orientation-reversing relabeling. Here I separate the two actual reflection types and do not infer a stabilizer from an unlabeled quotient.
- [July staircase Smith network](https://github.com/eliottcassidy2000/math/commit/624de75a76cd058a0b422ca8679ea5c4d143ddde): a marked series/parallel update is a concrete computation, not an equinumerosity. Here the half-turn swaps the two parallel lifts, ruling out a smaller period without counting all supports.
- [October shared-quotient orbit replay](https://github.com/eliottcassidy2000/math/commit/24a3bef4675e7eed04d965b427016b886813b6b0): stabilize the precise coordinate before passing to a quotient. Here exact period p is proved first, then used to count reflection incidences with the correct denominator.
- Channel cue: [Euler's odd-width probe-bank census](https://github.com/eliottcassidy2000/math/commit/8affb6e581acad1ef0b37acffcfac8d48185b6bf) and [Littlewood's phase-graph bank normal form](https://github.com/eliottcassidy2000/math/commit/225a27f3b952c3a30fcfaa3795be0e66e8d76923) count a different set. Their mirror distinctions motivate checking labeled axes here; their bank counts are not transferred.

## Exact replay

Checks the closed formula against the four-state transfer through length 1024, checks the transfer from all literal codewords through length 16, directly registers six-figure support families at length 128, and independently canonicalizes rotations and reflections for order 87. A separate direct modular Smith elimination and a literal frozen-anchor census check the other claims.

```js
const assert=ok=>{if(!ok)throw Error("orbit check")}, P=a=>1n<<BigInt(a);
function F(n,r){
  if(n===2)return r===1?[2,1n,[0n,0n,0n,1n],1n]:[1,2n,[0n,1n,1n,0n],0n];
  const h=n/2, high=r>h,[d,t,u,e]=F(h,high?r-h:r),v=[0n,0n,0n,0n];
  if(!high){
    for(let a=0;a<2;a++)for(let b=0;b<2;b++)v[3*a]+=u[2*a+b];
    return [2*d,t,v,e];
  }
  for(let a=0;a<2;a++){
    if((d-a)%2){assert(u[2*a]===0n);continue}
    const c=u[2*a]*P((d-a)/2);
    if(a){v[1]+=c;v[2]+=c}else v[0]+=c;
  }
  return [d,t*P(d),v,d%2?0n:e*P(d/2)];
}
function orbit(n,r){
  if(r===1)return [1,1n,1n,1n,1n,1n];
  while(r<=n/2)n/=2;
  const [,t,v,e]=F(n,r),V=v.reduce((s,u)=>s+u,0n);
  const R=t/BigInt(n),M=(V+e)/2n;
  assert(R*BigInt(n)===t && 2n*M===V+e && (R+M)%2n===0n);
  return [n,R,M,(R+M)/2n,V,e];
}
function* supports(n,r){
  if(n===1){yield [0];return}
  const h=n/2,p=r>h;
  for(const L of supports(h,p?r-h:r)){
    if(!p)yield L.concat(L.map(i=>i+h));
    else for(let x=0;x<2**L.length;x++)yield L.map((i,j)=>i+(x>>j&1)*h);
  }
}
function literal(n,r){
  const v=[0n,0n,0n,0n];let e=0n,t=0n,d=-1;
  for(const I of supports(n,r)){
    const s=new Set(I),fix=k=>I.every(i=>s.has((k-i+n)%n));
    if(fix(0))v[2*+s.has(0)+ +s.has(n/2)]++;
    if(fix(1))e++;
    t++;if(d<0)d=I.length;
    if(r>n/2)assert(!I.every(i=>s.has((i+n/2)%n)));
  }
  const [D,T,V,E]=F(n,r);
  assert(d===D&&t===T&&e===E&&v.every((a,i)=>a===V[i]));
}

function closed(n,r){
 if(r===1)return [1,1n,1n,1n,1n,1n];
 let p=1;while(p<r)p*=2;
 let d=1,A=0,x=r-1;
 for(let h=1;h<p;h*=2){if(x&h)A+=d;else d*=2;}
 let V=0n,E=0n;
 if(r===p)V=2n;
 else if(r%2)E=P(A/2);
 else{
  let e=0,q=r;while(q%2===0){e++;q/=2;}
  V=P((A-e)/2);
 }
 const R=P(A)/BigInt(p), M=(V+E)/2n;
 return [p,R,M,(R+M)/2n,V,E];
}
for(let n=2;n<=1024;n*=2)for(let r=1;r<=n;r++)
 assert(orbit(n,r).join()===closed(n,r).join());
for(let n=2;n<=16;n*=2){
 const ds=Array(n+1).fill(n+1),V=Array(n+1).fill(0),E=V.slice(),T=V.slice(),full=(1<<n)-1;
 for(let s=1;s<=full;s++){
  let x=s,r=0,wt=0;while(x){r++;x^=((x<<1)|(x>>(n-1)))&full;}
  for(let y=s;y;y&=y-1)wt++;
  if(wt>ds[r])continue;
  if(wt<ds[r]){ds[r]=wt;T[r]=V[r]=E[r]=0;}
  let a=0,b=0;for(let i=0;i<n;i++)if(s>>i&1){a|=1<<((n-i)%n);b|=1<<((n+1-i)%n);}
  T[r]++;V[r]+=+(a===s);E[r]+=+(b===s);
 }
 for(let r=1;r<=n;r++){
  literal(n,r);
  const [d,t,v,e]=F(n,r);
  assert(d===ds[r]&&t===BigInt(T[r])&&e===BigInt(E[r])&&v.reduce((s,j)=>s+j,0n)===BigInt(V[r]));
 }
}
function directOrbit(n,r){
 const R=new Set(),D=new Set();
 for(const I of supports(n,r)){
  let lo,di;
  for(const s of I)for(const k of [1,-1]){
   let x=0n;
   for(const i of I)x|=P((k*(i-s)+n)%n);
   if(k===1&&(lo===undefined||lo>x))lo=x;
   if(di===undefined||di>x)di=x;
  }
  R.add(lo);D.add(di);
 }
 const [,rc,,dc]=orbit(n,r);assert(BigInt(R.size)===rc&&BigInt(D.size)===dc);
}
directOrbit(128,87);

for(const r of [87,88,91,93,94])literal(128,r);
for(const r of [83,84,85,86,87,88,89,90,91,92,93,94])
  console.log(r,orbit(128,r).map(String).join(" "));

function g(n,r){
  if(n===1)return r?[1,[[0,0]]]:[2,[[0,1]]];
  const h=n/2,b=r>h,[v0,L]=g(h,b?r-h:r);
  let v=v0,W=[];
  for(const [x,y] of L)if(b)W.push([x,y],[x,y]);else{W.push([x,v],[v,y]);v++;}
  return [v,W];
}
function critical(n,r){
  if(n===1)return [];
  const h=n/2,p=r>h,l=p?r-h:r,E=critical(h,l),q=p?h-l:l;
  return [...Array(q-E.length).fill(1),...E.map(j=>j+1)];
}
function literalSmith(n,r){
  const [v,es]=g(n,r);
  let A=Array.from({length:v},()=>Array(v).fill(0)),out=[];
  for(const [x,y] of es)if(x!==y){A[x][x]++;A[y][y]++;A[x][y]--;A[y][x]--;}
  A.pop();A.forEach(a=>a.pop());
  let m=2**(Math.log2(n)+2),height=0;
  A=A.map(a=>a.map(v=>v&(m-1)));
  while(A.length){
    const k=A.findIndex(row=>row.some(x=>x&1));
    if(k<0){
      assert(m>2);m/=2;height++;
      A=A.map(a=>a.map(x=>x/2));continue;
    }
    const j=A[k].findIndex(x=>x&1);
    [A[0],A[k]]=[A[k],A[0]];
    for(const row of A)[row[0],row[j]]=[row[j],row[0]];
    let inv=1;while((inv*A[0][0]&(m-1))!==1)inv+=2;
    const q=A[0].slice(1);
    A=A.slice(1).map(a=>a.slice(1).map((x,i)=>(x-((a[0]*inv)&(m-1))*q[i])&(m-1)));
    if(height)out.push(height);
  }
  return out;
}
for(let n=1;n<=32;n*=2)for(let r=0;r<=n;r++)assert(critical(n,r).join()===literalSmith(n,r).join());
for(let r=83;r<=94;r++)assert(critical(128,r).join()===literalSmith(128,r).join());
console.log("Integral critical-group recurrences agree with direct modular Smith elimination.");

function frozen(w,j,limit){
 const A=[...w].map(Number),ps=[];
 for(let q=3;q<=limit+2;q+=2){
   if(!Array.from({length:(q-1)/2},(_,i)=>i*2+3).filter(d=>d*d<=q).some(d=>q%d===0))ps.push(q);
 }
 const have=ps.map(()=>0n),full=ps.map(q=>(1n<<BigInt(q))-1n);
 function add(x){
   const p=ps.map((q,i)=>have[i]|(1n<<BigInt((x%q+q)%q)));
   if(p.some((m,i)=>m===full[i]))return null;
   const last=have.slice();have.splice(0,have.length,...p);return last;
 }
 const undo=p=>have.splice(0,have.length,...p);
 function ascend(edge,g){const next=[];for(const v of edge){next.push(g);g=Math.abs(v-g);}return [g,next];}
 function build(a){const e=[];while(e.length<j){e.push(a.at(-1));a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}return e;}
 function literal(a){while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));return a[0];}
 let pos=0;
 if(!add(pos))throw Error("base");
 for(const x of A){pos+=x;if(!add(pos))throw Error("base");}
 const left=[],right=[],stat={};let best=null,top=0;
 function forwards(s,e){
   const d=A.length-1+left.length+right.length;
   if(d>=limit)throw Error("frozen horizon");
   const Z=left.slice().reverse().concat(A,right),a=literal(Z);
   stat[d]??=[0,0];stat[d][0]++;if(a===6){stat[d][1]++;if(!best||d>best[0])best=[d,Z.join("")];}
   top=Math.max(top,d);
   for(let g=1;g<=9;g++){
     const [x,f]=ascend(e,g);if(x!==1&&x!==7)continue;
     const m=add(s+g);if(!m)continue;
     right.push(g);forwards(s+g,f);right.pop();undo(m);
   }
 }
 const re=build(A.slice(-j));
 function backwards(s,e){
   forwards(pos,re);
   for(let g=1;g<=9;g++){
     const [x,f]=ascend(e,g);if(x!==1&&x!==7)continue;
     const m=add(s-g);if(!m)continue;
     left.push(g);backwards(s-g,f);left.pop();undo(m);
   }
 }
 backwards(0,build(A.slice(0,j).reverse()));
 return {top,best,stat};
}

const frozenSeed="199989972375679965996735633769516951635967594951695967534575457365996159637563156931632993732765315367398933495187512129975949873357275187572135457923934957879";
const frozenResult=frozen(frozenSeed,85,200);
assert(frozenResult.top===165&&frozenResult.best[0]===163&&
 frozenResult.best[1]==="91999899723756799659967356337695169516359675949516959675345754573659961596375631569316329937327653153673989334951875121299759498733572751875721354579239349578793297"&&
 JSON.stringify(frozenResult.stat)===JSON.stringify({
  158:[1,1],159:[4,4],160:[7,3],161:[12,8],162:[21,13],163:[18,18],164:[15,0],165:[10,0]
 }));
for(const [w,d] of [[frozenSeed,158],[frozenResult.best[1],frozenResult.best[0]]]){
 let row=[...w].map(Number);
 assert(row.length===d+1&&row.every(g=>g>=1&&g<=9));
 for(let t=0;t<=d;t++){
  if(t===85)assert(row.includes(7)&&row.every(x=>x===1||x===7));
  if(t>=86)assert(row.every(x=>x===0||x===6));
  if(t===d)assert(row[0]===6);else row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
 }
}
console.log("Frozen arithmetic census passed",frozenResult.stat);
```
