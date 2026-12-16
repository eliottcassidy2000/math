# Exact survival of transversals in the background-free matching graph

**FINITE-EXACT**, synthetic width-eight prime wheels, not consecutive-prime realization. The [background-free capacities](https://github.com/eliottcassidy2000/math/blob/8fd2bfad121347e4daa7f5719c3483f06619f677/research/ramanujan-gilbreath-exact-background-free-disjoint-pair-capacities.md) separate 16 disjoint pair conflicts visible in the graph from 10 in a pure matching complex. Replace that yes/no test by the exact maximum number of surviving maximal transversals. A transversal chooses one endpoint from each conflicted pair. Among full continuations over the original two-block prefix, with no backgrounds, the answer for k pairs is **2^k for k≤10, and exactly 1,536 for every 11≤k≤16**.

At 11 pairs this retains three quarters of the 2,048 transversals. From 11 to 16, adding pairs never increases the number that survive; at saturation **64,000 of the 65,536** fail in spite of avoiding every forbidden pair. These are failed *maximal transversals*, not a count of minimal extra obstructions. The [atlas's comparison of rank and private holes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-wheel-span-and-private-holes.md) is also relevant here: pair incidence and parity rank both forget which named selections have a common omitted residue.

## Product principle

A pair union has at most 33 addresses. For any global matching with k edges, assign each edge to a witnessing prime ≤31. On each prime the assigned pairs form an induced matching in the normalized wheel graph on letters; a crossing edge there would be a crossing edge globally. Every surviving global transversal restricts to a local survivor in each assigned group. The groups partition the k pairs, so the number of global survivors is at most the product of the local survivor counts. Duplicate witnesses at multiple primes do not invalidate this upper bound: just assign a pair once.

Conversely choose maximizing local induced matchings, with their own normalized ratios c, signs and named letters. Give each endpoint the silent letter t≡−c on every other designated wheel. The standard CRT and rescaling construction permits those ratios and letters simultaneously, preserving C<3K and the strict second hit. Other small wheels are collapsed except 3, whose common hole is preserved by C≡K≠0 and t≡2 mod 3. Larger primes cannot fill by cardinality. The resulting global graph has exactly the designated edges, and its survivor count is the product. Thus maximizing the product over assignments of the k pairs is exact, not merely a product bound.

## Local census

For local matching size j, the maximum survivor counts indexed from j=0 are:
```
11: 1,2
13: 1,2,4
17: 1,2,4,8,8,8,8,8
19: 1,2,4,6,6
23: 1,2,4
```
The remaining primes ≤31 have no conflict edges. A partial transversal is stored by its intersection of omission sets; adding each new pair extends its two choices separately and drops empty intersections. Distinct transversals are counted separately even if they leave the same mask. At saturation the assigned counts are 1,2,7,4,2; the exact maximum product is 2·4·8·6·4=1,536. The script also constructs actual integer tapes and independently tests every pair and every transversal at k=11 and k=16.

```js

function calc(p) {
 const mod=(x)=>(x%p+p)%p,U=2**p-1, R=[{g:1,c:null,E:[]}];
 for(let c=0;c<p;c++){
  let z=0,H=1;for(let i=0;i<16;i++){z=mod(z+c+(i<8?(i&1?0:1):5));H|=1<<z;}
  if(H===U)continue;
  const B=[];
  for(let t=0;t<p;t++){let S=H;for(let j=1;j<=8;j++)S|=1<<mod(z+j*(c+t));if(S!==U)B.push([t,U^S]);}
  const adj=(i,j)=>!(B[i][1]&B[j][1]);
  const E=[];for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++)if(adj(i,j))E.push([i,j]);
  const compat=([i,j],[k,l])=>i!==k&&i!==l&&j!==k&&j!==l&&!adj(i,k)&&!adj(i,l)&&!adj(j,k)&&!adj(j,l);
  function go(T,A,good){
   if(!R[T.length]||good.length>R[T.length].g)R[T.length]={g:good.length,c,E:T.map(e=>e.map(i=>B[i][0]))};
   for(let i=0;i<A.length;i++){
    let e=A[i],N=good.flatMap(h=>e.map(v=>h&B[v][1]).filter(Boolean));
    go([...T,e],A.slice(i+1).filter(q=>compat(e,q)),N);
   }
  }
  go([],E,[U^H]);
 }
 return R;
}
function dp(rows) {
 let R=[{g:1,k:[]}];
 for(let row of rows){
  let S=[];
  for(let i=0;i<R.length;i++)for(let j=0;j<row.length;j++){
   const g=R[i].g*row[j].g;if(!S[i+j]||g>S[i+j].g)S[i+j]={g,k:[...R[i].k,j]};
  }
  R=S;
 }
 return R;
}
const P=[5,7,11,13,17,19,23,29,31], R=P.map(calc), T=dp(R);
const want=[[1],[1],[1,2],[1,2,4],[1,2,4,8,8,8,8,8],[1,2,4,6,6],[1,2,4],[1],[1]];
if(JSON.stringify(R.map(row=>row.map(z=>z.g)))!==JSON.stringify(want))throw Error("local maxima");
if(T.map(x=>x.g).join()!=="1,2,4,8,16,32,64,128,256,512,1024,1536,1536,1536,1536,1536,1536")throw Error("frontier");

function physical(k) {
 const Q=P.map((p,i)=>[p,R[i][T[k].k[i]]]).filter(([,r])=>r.E.length);
 function mod(x,p){return (x%p+p)%p;}
 function crt(A){
  let x=0n,m=1n;for(let [p,b] of A){p=BigInt(p);b=BigInt(b);while(mod(x,p)!==mod(b,p))x+=m;m*=p;}
  return [x,m];
 }
 let [C,m]=crt([[2,0],[3,2],...Q.map(([p,r])=>[p,2*r.c])]);
 const K=m+2n,F=C+5n*K, pairs=Q.flatMap(([p,r])=>r.E.map(e=>[p,e]));
 const ts=pairs.flatMap(([p,e])=>e.map(a=>{
  let [x,M]=crt([[3,2],...Q.map(([q,r])=>[q,p===q?a:-r.c])]);
  while(C+x*K<=2n*F)x+=M;
  return x;
 }));
 const all=[];
 for(let p=2;p<=17+16*k;p++){let prime=true;for(let j=2;j*j<=p;j++)if(p%j===0)prime=false;if(prime)all.push(p);}
 const D=all.filter(p=>p!==3&&!Q.some(([q])=>q===p)).reduce((w,p)=>w*BigInt(p),1n);
 if(!(F>2n*(C+K))||new Set(ts).size!==ts.length)throw Error("hit or repeated label");
 const W=all.map(p=>{
  const q=BigInt(p), bit=x=>1n<<mod(x,q),U=(1n<<q)-1n;
  let z=0n,H=1n;
  for(let i=0;i<16;i++){z+=D*(i<8?(i%2?C:C+K):F);H|=bit(z);}
  const B=ts.map(t=>{let S=H;for(let j=1;j<=8;j++)S|=bit(z+D*BigInt(j)*(C+t*K));return S;});
  for(let i=0;i<B.length;i++){
   if(B[i]===U)throw Error("single");
   for(let j=i+1;j<B.length;j++){
    if(((B[i]|B[j])===U)!==(i%2===0&&j===i+1&&p===pairs[i/2][0]))throw Error("pair");
   }
  }
  return [H,U,B];
 });
 let G=0;
 for(let v=0;v<(1<<k);v++){
  if(W.every(([H,U,B])=>{for(let j=0;j<k;j++)H|=B[2*j+(v>>j&1)];return H!==U;}))G++;
 }
 return G;
}
if(physical(11)!==1536||physical(16)!==1536)throw Error("physical count");

```
