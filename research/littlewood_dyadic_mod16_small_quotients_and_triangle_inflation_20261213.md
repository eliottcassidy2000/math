# A mod-16 inflation exclusion, and an exact directed-triangle bound

For tournaments whose traces agree modulo 16 while a determinant coefficient differs modulo 2, the unrestricted minimum is still in **[16,20]**. The upper endpoint is the double lift of the [strong ten-vertex mod-eight seed](https://github.com/eliottcassidy2000/math/commit/16c3db482095eba326f190293f038f718cf301b0). I tested whether changing block sizes or using a different small quotient can do better:

- At widths 16–19, no positive-size transitive inflation of any tournament with at most seven quotient vertices hides a unit from the transitive comparison. The same exclusion holds for every nonuniform inflation of the quoted ten-vertex seed.
- By the [Frobenius-strip reduction](https://github.com/eliottcassidy2000/math/commit/3b574db42ee7aacbdac09ca90f54acc69d538846), through width 18 this rules out a hidden-unit pair with both members in those families, not just a match against transitive. At width 19 I also compared arbitrary pairs of inflations with at most six quotient vertices or the ten-vertex seed. There is no pair in this smaller family. The width-19 arbitrary-pair exclusion does not include seven-vertex cores.

Separately, for every dyadic precision q=2^r with r≥1, the smallest transitive inflation of a directed triangle hiding a unit from the transitive comparison has exactly **2q vertices**, with block sizes (q/2,q/2,q) up to rotation. This is a closed analytic bound for that family.

## Why weighted triangles cannot beat 2q

For a quotient adjacency A and positive sizes s_i, the [block determinant identity](https://github.com/eliottcassidy2000/math/commit/3b574db42ee7aacbdac09ca90f54acc69d538846) gives
```
D(z)=Σ_T (−1)^|T| det(A[T]) ∏_(i∈T) [(1+z)^{s_i}−1].
```
It follows by factoring the block-diagonal within-block matrices (determinant one), then applying the rank-one determinant lemma to the constant cross-block matrices. The scalar from block i is z·1ᵀ(I−zT_i)^−1 1=(1+z)^{s_i}−1, by counting increasing vertex subsets.

For a directed triangle, use the shifted variable u=1+z. Then D=1−P(u), where
```
P(u)=(u^a−1)(u^b−1)(u^c−1).
```
By the formal logarithmic-derivative identity the traces vanish modulo q exactly when D'(z) does. Integer shift and inverse shift preserve the coefficientwise divisibility, so this is equivalent to q | P'(u). The monic top term forces n=a+b+c to be a multiple of q. Let s be the smallest block size and m its multiplicity. The coefficient of u^s in P is m, since a sum of two positive block sizes exceeds s. Hence q | ms. At n=q this forces ms=q and makes all three sizes equal, impossible since 3 does not divide q. At n=2q, s≤2q/3. If m is odd then q | s, impossible, so m=2; now s is a positive multiple of q/2 at most 2q/3, hence s=q/2. This forces the remaining size q. For these sizes put w=u^(q/2): P=(w−1)^2(w²−1), whose w-derivative is even; the chain rule gives q | P'. Its lowest nonconstant u term shows the trace agreement is exactly q-adic in the sense v_2=r. Modulo 2 the leading z coefficient is odd at degree 2q. Every inflated directed triangle is strongly connected.

The n=q obstruction uses only the monic top term and smallest subset sum. In the wider model of a single directed cycle of length ℓ≥3 with transitive blocks, a solution at n=q exists exactly when ℓ divides q, and must have every size q/ℓ. Sufficiency follows by differentiating the ℓth power of the identical block polynomial. For tournaments this model is literal only at ℓ=3.

## Exact finite coverage

On n vertices D has degree at most n, and all traces vanish modulo 16 exactly when j·[z^j]D=0 modulo 16 for every j, by D(0)=1. At n≤19, only degree 16 can be odd. The highest-degree coefficient of the inflated determinant at degree n equals (−1)^k det(A) for quotient size k: any omitted block strictly reduces the top degree. This lets us skip a quotient if it has the wrong top parity for that width. Choose one labeled representative from each isomorphism class by marking its whole permutation orbit, and enumerate **ordered** positive thickness lists, preserving all assignments to distinguished vertices. The raw class-times-list counts over quotient sizes 3–7 are 2,468,858; 3,920,576; 6,021,536; and 8,985,282 at widths 16,17,18,19. Orientations with fewer than three quotient vertices are transitive and trivial. For the ten-vertex seed the corresponding counts are 5,005; 11,440; 24,310; and 48,620. The uniform two-block-per-vertex case at width 20 is the positive control.

At width 19, the only possible residues of either determinant in a hidden pair are 1, 1+z³, 1+z^16, and (1+z³)(1+z^16), by the binary Frobenius strip. Among the compared cores (up to six, plus the ten-vertex seed), 13,412 labeled-with-thickness candidates survive the filter with the degree-16 bit off and 411 with it on. Their resulting 33 and 15 distinct trace signatures respectively, evaluated through degree 38, are disjoint. That prefix suffices because the numerator of the difference of logarithmic derivatives after multiplying by z has degree at most 38, with unit denominator. Only computations modulo 16 are needed after the small exact principal minors.

## Replay (Node.js)

```js

function* perm(A){if(!A.length){yield [];return;}for(let i=0;i<A.length;i++)for(const L of perm(A.filter((_,j)=>j!==i)))yield [A[i],...L];}
function* reps(p){
 const pairs=[];for(let i=0;i<p;i++)for(let j=i+1;j<p;j++)pairs.push([i,j]);
 const N=1<<pairs.length,marked=new Uint8Array(N),maps=[...perm(Array.from({length:p},(_,i)=>i))];
 for(let w=0;w<N;w++)if(!marked[w]){
  const A=Array.from({length:p},()=>new Uint8Array(p));pairs.forEach(([i,j],b)=>{A[i][j]=(w>>b)&1;A[j][i]=1-A[i][j];});
  for(const f of maps){let v=0;pairs.forEach(([i,j],b)=>v|=A[f[i]][f[j]]<<b);marked[v]=1;}
  yield [w,A];
 }
}
function det(M){
 let sign=1,past=1,n=M.length;if(!n)return 1;
 for(let i=0;i+1<n;i++){
  let r=i;while(r<n&&!M[r][i])r++;
  if(r===n)return 0;
  if(r!==i){[M[r],M[i]]=[M[i],M[r]];sign=-sign;}
  const p=M[i][i];for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++)M[j][k]=(p*M[j][k]-M[j][i]*M[i][k])/past;
  past=p;
 }
 return sign*M[n-1][n-1];
}
function* comp(n,p,a=[]){if(p===1){yield [...a,n];return;}for(let j=1;j<=n-p+1;j++)yield*comp(n-j,p-1,[...a,j]);}
const bin=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a;};
const Z=Array.from({length:21},(_,n)=>Uint8Array.from({length:n+1},(_,j)=>j&&(bin(n,j)&15)));
const cache=new Map([["",Uint8Array.of(1)]]);
function prod(s){const key=s.join(",");if(cache.has(key))return cache.get(key);
 const q=prod(s.slice(0,-1)),z=Z[s.at(-1)],out=new Uint8Array(q.length+z.length-1);
 for(let j=s.length-1;j<q.length;j++)if(q[j])for(let i=1;i<z.length;i++)out[i+j]=(out[i+j]+q[j]*z[i])&15;
 cache.set(key,out);return out;
}
function minors(A){
 const p=A.length,M=[];
 for(let m=1;m<(1<<p);m++){
  const I=[];for(let i=0;i<p;i++)if(m>>i&1)I.push(i);
  const c=((-1)**I.length*det(I.map(i=>I.map(j=>A[i][j]))))&15;
  if(c)M.push([I,c]);
 }
 M.sort(([A],[B])=>A.length-B.length);return M;
}
function scan(A,n,C){
 const M=minors(A),tri=M.filter(([I])=>I.length===3);
 const out=[];
 for(const a of C){
  let v=0;for(const [I,c] of tri)v+=c*a[I[0]]*a[I[1]]*a[I[2]];
  if(v&15)continue;
  const pr=M.map(([I,c])=>[prod(I.map(i=>a[i]).sort((a,b)=>a-b)),c]);
  let pass=true;
  for(const j of [5,7,9,11,13,15,17,19,6,10,14,18,4,12,8,16,20])if(j<=n){
   let v=0;for(const [f,c] of pr)v+=(f[j]??0)*c;
   if((v*j)&15){pass=false;break;}
  }
  if(!pass)continue;
  let d16=0;for(const [f,c] of pr)d16+=(f[16]??0)*c;
  if(d16&1){
   const D=Uint8Array.from({length:n+1},(_,j)=>j===0?1:pr.reduce((s,[f,c])=>s+(f[j]??0)*c,0)&15);
   out.push([a,Array.from(D)]);
  }
 }
 return out;
}

const seed10=[670,336,698,34,200,787,557,618,221,282].map(m=>
 Array.from({length:10},(_,j)=>m>>j&1));
const small=[],zero=[];
for(let p=3;p<=7;p++){
 const C=[16,17,18,19].map(n=>[...comp(n,p)]);let classes=0;
 for(const [w,A] of reps(p)){
  classes++;if(p<=6)small.push([w,A]);
  const odd=det(A.map(row=>Array.from(row)))&1;
  for(let n=16;n<=19;n++)if((n===16)===!!odd)
   if(scan(A,n,C[n-16]).length)throw Error("unexpected witness "+[p,n,w]);
 }
 zero.push([p,classes,C.map(x=>x.length)]);
}
if(String(zero.map(x=>x[1]))!=="2,4,12,56,456")throw Error("quotient census");
for(let n=16;n<=19;n++)if(scan(seed10,n,[...comp(n,10)]).length)
 throw Error("unexpected ten-core witness");
if(!scan(seed10,20,[[2,2,2,2,2,2,2,2,2,2]]).length)throw Error("positive control");
const N=19, Q=16, strip=new Set([1,9,65537,589833]), seen=new Map(), accepted=[0,0], distinct=[new Set(),new Set()], hits=[];
function add(A,kind,w){
 const M=minors(A);
 let tried=0;
 for(const a of comp(N,A.length)){
  tried++;
  const F=M.map(([I,c])=>[prod(I.map(i=>a[i]).sort((a,b)=>a-b)),c]);
  let parity=1;
  for(const [f,c] of F)if(c&1){for(let j=3;j<f.length;j++)if(f[j]&1)parity^=1<<j;}
  if(!strip.has(parity))continue;
  const high=parity>>16&1;
  accepted[high]++;
  const D=Uint8Array.from({length:N+1},(_,j)=>j===0?1:F.reduce((s,[f,c])=>s+c*(f[j]??0),0)&15);
  const Y=Uint8Array.of(...Array(2*N+1).fill(0));for(let j=1;j<=2*N;j++){let z=j<=N?-j*D[j]:0;for(let i=1;i<=N&&i<j;i++)z-=D[i]*Y[j-i];Y[j]=z&15;}
  const k=String(Y);distinct[high].add(k);
  const old=seen.get(k);
  if(old&&old.high!==high){if(hits.length<10)hits.push([old,{kind,w,a,high,D:Array.from(D)}]);}
  if(!old)seen.set(k,{kind,w,a,high,D:Array.from(D)});
 }
 return tried;
}

for(const [w,A] of small)add(A,A.length,w);
add(seed10,10,"seed");
if(hits.length||String(accepted)!=="13412,411"||String(distinct.map(x=>x.size))!=="33,15")
 throw Error("width 19 comparison");
console.log({zero,accepted,signatures:distinct.map(x=>x.size)});

```
