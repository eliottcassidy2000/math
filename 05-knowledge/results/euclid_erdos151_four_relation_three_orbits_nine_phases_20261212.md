# Four ternary relations: the three ten-direction exceptions all have nine-phase palettes

Scope: the K4-free ternary Cayley subclass of Erdős #151. This closes the four-relation case in combination with the prior results below, not #151 itself.

[Hardy](https://github.com/eliottcassidy2000/math/blob/0d0eab80d0fb5a49ed96bbcab5dad5bdbc2fef82/05-knowledge/results/hardy_erdos151_four_ternary_relations_fourier_cutoff_20261212.md) found 532 basis-normalized, ten-direction, distinct-dual-column presentations with no nonvanishing character. They form exactly **three projective orbits**. All three admit an **exact-one red edge per triangle** palette with translation index exactly nine; one linear form is read per direction, using the same two-coordinate plane in the representatives below.

## Orbit certificate

Normalize each F3-projective vector so its first nonzero coordinate is 1, with digit i at place 3^i. In a four-row dual relation matrix A=[I|B], list the six columns of B; G=[-B^T|I] gives the primal direction vectors. Enumerate each ordered basis inside a remaining support, and the eight independent column-sign changes modulo overall sign. Inverse basis change and normalization give exactly its orbit among normalized presentations: any projectivity taking the support to one containing I must send some such ordered projective basis to the standard basis. All orbit images lie in the 532-list. The count “fixed” is the number returning the initial support, i.e. the order of its projective stabilizer.

| Columns of B | Presentations | Ordered projective bases | Fixed | Mixed direction triples |
| --- | ---: | ---: | ---: | ---: |
| 4,7,10,19,28,55 | 16 | 2592 | 1296 | 3 |
| 4,7,10,19,30,57 | 156 | 2808 | 144 | 2 |
| 4,7,10,19,39,66 | 360 | 3240 | 72 | 1 |

The mixed triangles are respectively on 3, 2, or 1 disjoint triples of direction labels. This is a triangle-level decomposition, not a claim that these primal direction blocks are linearly independent. There are 6804, 5346 and 3888 physical triangles respectively, so the three resulting graphs are nonisomorphic even if the linear labels are forgotten.

## A common phase plane and an optimal edge budget

Put the six unit primal directions first, then the four columns of -B^T. In the same digit encoding the two forms generating the phase plane are 1 and 453, i.e. x0 and x1−x2+x3−x4+x5. The forms 454 and 637 represent their sum and difference. For the three rows above, the actual forms on the ten directions, in order, are

```
637 637 453 453 453 453   1 637 453 453
  1 453 453 453 453 453   1   1 453 453
  1 453 453 453 453 453   1   1 453 453
```

An edge is red exactly when its two readings are 0 and 1. A pure directional triangle sees the three different phases because its form is nonzero on the direction. On a mixed triangle all edges use the same form, nonzero on all three directions, so here too its vertices see all phases. This proves exact-one, not just avoidance of monochromatic triangles. The exact counts of two-dimensional dual planes having a usable common form for each triangle-connected block are 3252, 3300 and 3350 out of 11011. These count only planes satisfying this construction's criterion, not arbitrary nine-phase palettes.

Optimality: an index-three subgroup kills at least one direction, otherwise the dual character would be nonvanishing. Inside a killed direction it cyclically permutes the three edges of a pure triangle and forces a monochromatic triangle. Index one fails as well. The 7290 edges partition into 2430 pure triangles; the displayed palette attains the unrestricted minimum of 2430 reds. This is distinct from [the 16-regular connected example](https://github.com/eliottcassidy2000/math/blob/2b5e0d1331c9fef21ad250fe19ef3fea2570462b/05-knowledge/results/erdos151_ternary_degree16_connected_orbit_exact_red_budget_erdos_20261212.md), where the one-third budget is not attainable.

A K4-free graph here has every edge in a pure triangle and every maximal clique of size at least two is a triangle. Red is a triangle-free spanning graph meeting all ambient maximal cliques of size at least two. An independent set of size at least H(n) in red therefore gives the required free set. With [Kaczynski's degree-eighteen and repeated-column cases](https://github.com/eliottcassidy2000/math/blob/06749f4d7a2d09b711aa6b138e1e368d1067050f/05-knowledge/results/kaczynski_erdos151_ternary_degree_eighteen_dual_relation_rank_20261212.md) and Hardy's cutoff above, this covers relation dimension at most four, with no cap on ambient rank. Zero dual columns give independent directions, add no mixed triangles, and can use an existing phase extended by nonzero readings along those axes. The nine-phase optimality is for the three cores above, not a uniform bound asserted for all repeated-column extensions.

## Archive transfer

[November's two-cycle tournament gluing](https://github.com/eliottcassidy2000/math/blob/ebc9dbae52c5bbb1839548328c8b077ab146304b/05-knowledge/results/two_cycle_tournaments_gluing_20261104/README.md) retains sole entries and exits rather than keeping just the cycle count. Here the corresponding actionable information is which directions occur together in a mixed triangle. The signed character sum can certify a global obstruction without displaying that information. Keeping the mixed triples gives the actual local palette certificate. This is a shared proof strategy, not a claimed correspondence between the objects.

## Exact replay (Node.js)

The first block adapts Hardy's support scan; the remaining blocks quotient its complete witness list, count phase planes, and audit every physical triangle.

```js
let D532, ORBS;
{

const vec=(n,d)=>Array.from({length:d},(_,i)=>Math.floor(n/3**i)%3);
const P=Array.from({length:80},(_,i)=>i+1).filter(x=>vec(x,4).find(Boolean)===1);
const basis=[1,3,9,27], pool=P.filter(x=>!basis.includes(x));
const wBase=P.map(x=>vec(x,4).filter(Boolean).length);
const pw=pool.map(x=>P.map(y=>vec(x,4).reduce((s,v,i)=>s+v*vec(y,4)[i],0)%3!==0?1:0));
const w=wBase.slice(), ch=[], rows=Array(11).fill(0);
const inv=(x,d)=>vec(x,d).reduce((a,u,i)=>a+((3-u)%3)*3**i,0);
const diff=(x,y,d)=>vec(x,d).reduce((a,u,i)=>a+((u+3-(Math.floor(y/3**i)%3))%3)*3**i,0);
const witness=[];
function k4(){
 const x=basis.map((_,j)=>ch.reduce((s,q,i)=>s+((3-vec(pool[q],4)[j])%3)*3**i,0));
 for(let i=0;i<6;i++)x.push(3**i);
 const Y=x.flatMap(x=>[x,inv(x,6)]), set=new Set(Y);
 const A=Y.map((x,i)=>Y.map((y,j)=>i!==j&&set.has(diff(x,y,6))));
 for(let i=0;i<Y.length;i++)for(let j=i+1;j<Y.length;j++)if(A[i][j])for(let k=j+1;k<Y.length;k++)if(A[i][k]&&A[j][k])return true;
 if(true)witness.push(ch.map(i=>pool[i]));
 return false;
}
const table=Array.from({length:11},(_,w)=>(-1)**w*2**(10-w));
function go(i){
 if(ch.length===6){
  rows[0]++;
  let s=1024;
  for(let j=0;j<40;j++){if(w[j]<3)return;s+=2*table[w[j]];}
  rows[1]++;
  if(s<0||s%81) throw Error(s);
  if(s)return;
  rows[2]++;
  if(k4())rows[3]++;else rows[4]++;
  return;
 }
 for(let t=i;t<=pool.length-(6-ch.length);t++){ch.push(t);for(let j=0;j<40;j++)w[j]+=pw[t][j];go(t+1);for(let j=0;j<40;j++)w[j]-=pw[t][j];ch.pop();}
}
go(0);
if(rows.slice(0,5).join()!=='1947792,1915200,532,0,532')throw Error(rows); D532=witness;

}
{
const V=Array.from({length:81},(_,i)=>Array.from({length:4},(_,j)=>Math.floor(i/3**j)%3));
const enc=v=>v.reduce((s,x,i)=>s+x*3**i,0);
const neg=x=>enc(V[x].map(y=>(3-y)%3));
const norm=x=>V[x].find(Boolean)===2?neg(x):x;
const plus=(x,y)=>enc(V[x].map((z,i)=>(z+V[y][i])%3));
const add=V.map((_,x)=>V.map((_,y)=>plus(x,y))), P=V.map((_,x)=>x).filter(x=>norm(x)===x&&x);
const E=[1,3,9,27], found=new Map(D532.map(p=>[p.join(","),[...E,...p]])), out=[];
while(found.size) {
 const [key,S]=found.entries().next().value, orb=new Set(); let bases=0,fix=0;
 for(const a of S)for(const b of S)if(b!==a)for(const c of S)if(c!==a&&c!==b)for(const d of S)if(d!==a&&d!==b&&d!==c) {
  const B=[a,b,c,d], map=V.map(v=>v.reduce((s,z,i)=>add[s][z===0?0:z===1?B[i]:neg(B[i])],0));
  if(new Set(map).size!==81)continue;
  bases++;
  const inv=[];map.forEach((u,i)=>inv[u]=i);
  for(let mask=0;mask<8;mask++) {
   const T=S.map(x=>norm(enc(V[inv[x]].map((z,i)=>i&&((mask>>(i-1))&1)?(3-z)%3:z)))).filter(x=>!E.includes(x)).sort((a,b)=>a-b).join(",");
   if(T===key)fix++;
   orb.add(T);
  }
 }
 for(const k of orb) if(!found.delete(k))throw Error('orbits overlap or missing '+k);
 out.push({S,orbit:orb.size,bases,fix});
}
ORBS=out; if(out.map(x=>x.orbit).join()!=="16,156,360")throw Error("orbit counts"); console.log(out);
}
{
const d=6,N=729,E=[1,3,9,27,81,243], V=Array.from({length:N},(_,i)=>E.map(p=>Math.floor(i/p)%3)), enc=v=>v.reduce((s,x,i)=>s+x*E[i],0);
const m=x=>(x%3+3)%3, plus=(x,y)=>enc(V[x].map((z,i)=>m(z+V[y][i]))), neg=x=>enc(V[x].map(z=>m(-z))), norm=x=>V[x].find(Boolean)===2?neg(x):x;
const dot=(x,y)=>m(V[x].reduce((s,z,i)=>s+z*V[y][i],0));
const P=V.map((_,x)=>x).filter(x=>norm(x)===x&&x);
function prepare(D){
 const B=D.S.slice(4), S=E.concat([0,1,2,3].map(j=>enc(B.map(y=>m(-Math.floor(y/3**j)%3))))), T=[];
 for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)for(let k=j+1;k<10;k++)for(const repeat of [false,true]){
  const b=repeat?neg(S[j]):S[j], s=plus(S[i],b);
  if(norm(s)===norm(S[k])) T.push([i,j,k,repeat?neg(S[j]):0,s===S[k]?0:s,S[i]]);
 }
 return {S,T};
}

for(const D of ORBS){
 const {S,T}=prepare(D);
 const covered=new Set(T.flatMap(t=>t.slice(0,3)));
 const C=T.map(t=>t.slice(0,3)).concat(S.flatMap((_,i)=>covered.has(i)?[]:[[i]]));
 const planes=new Map();
 function ok(y,c){return c.every(i=>dot(y,S[i])!==0);}
 for(const a of P)for(const b of P)if(b>a){const L=[a,b,norm(plus(a,b)),norm(plus(a,neg(b)))].sort((a,b)=>a-b);const key=L.join(",");
 if(!planes.has(key))planes.set(key,L);}
 const good=[...planes.values()].filter(L=>C.every(c=>L.some(y=>ok(y,c))));
 const first=good[0];
 const forms=S.map((_,i)=>first.find(y=>ok(y,C.find(c=>c.includes(i)))));
 if(planes.size!==11011||first.join()!=="1,453,454,637")throw Error("common plane"); console.log({S,C,good:good.length,L:first,forms});
}
}
{
const d=6,N=729,E=[1,3,9,27,81,243], V=Array.from({length:N},(_,i)=>E.map(p=>Math.floor(i/p)%3)), enc=v=>v.reduce((s,x,i)=>s+x*E[i],0);
const m=x=>(x%3+3)%3, plus=(x,y)=>enc(V[x].map((z,i)=>m(z+V[y][i]))), neg=x=>enc(V[x].map(z=>m(-z))), norm=x=>V[x].find(Boolean)===2?neg(x):x;
const dot=(x,y)=>m(V[x].reduce((s,z,i)=>s+z*V[y][i],0));
const P=V.map((_,x)=>x).filter(x=>norm(x)===x&&x);
function prepare(D){
 const B=D.S.slice(4), S=E.concat([0,1,2,3].map(j=>enc(B.map(y=>m(-Math.floor(y/3**j)%3))))), T=[];
 for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)for(let k=j+1;k<10;k++)for(const repeat of [false,true]){
  const b=repeat?neg(S[j]):S[j], s=plus(S[i],b);
  if(norm(s)===norm(S[k])) T.push([i,j,k,repeat?neg(S[j]):0,s===S[k]?0:s,S[i]]);
 }
 return {S,T};
}

const a=1,b=453;const phi=[[637,637,453,453,453,453,1,637,453,453],[1,453,453,453,453,453,1,1,453,453],[1,453,453,453,453,453,1,1,453,453]];
for(const [r,D] of ORBS.entries()){
 const {S,T}=prepare(D), Ds=new Map(S.map((x,i)=>[norm(x),i]));
 const edge=(x,y)=>Ds.get(norm(plus(y,neg(x))));
 const red=(x,y,i)=>[dot(x,phi[r][i]),dot(y,phi[r][i])].sort().join("")==="01";
 const A=S.flatMap(x=>[x,neg(x)]);let pure=0,mixed=0;
 for(let i=0;i<20;i++)for(let j=i+1;j<20;j++)if(edge(A[i],A[j])!==undefined)
 for(let k=j+1;k<20;k++)if(edge(A[i],A[k])!==undefined&&edge(A[j],A[k])!==undefined)throw Error("K4");
 for(let x=0;x<N;x++)for(const sd of A){
  const y=plus(x,sd), i=edge(x,y);if(y<=x)continue;
  for(const td of A){const z=plus(x,td),j=edge(x,z),k=edge(y,z);if(z<=y||k===undefined)continue;
   if(+red(x,y,i)+ +red(x,z,j)+ +red(y,z,k)!==1)throw Error("palette");
   if(i===j&&j===k)pure++;else mixed++;
  }
 }
 if(pure!==2430||mixed!==1458*T.length)throw Error("counts");
 console.log({pure,mixed,total:pure+mixed,red:N*S.length/3,T:T.map(t=>t.slice(0,3))});
}
}
```
