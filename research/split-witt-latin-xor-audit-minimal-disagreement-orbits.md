# Only four types of minimal disagreement obstruct a clean XOR audit

In one order-four ternary Latin block, take target F₀(x,y,z)=x+y+z over F₂². For each other legal table F, let D(F) be its set of changed input cells relative to F₀. A clean bank certifies F₀ exactly when it meets every **inclusion-minimal** D(F). The full 55,296-table census reduces to 744 such sets, each realized by exactly one competing table. They form four named symmetry orbits:

| Orbit size | Changed cells | Geometry of the agreement set |
|---:|---:|---|
| 24 | 8 | complement of an elementary binary box |
| 48 | 48 | affine four-flat (first orbit) |
| 96 | 48 | affine four-flat (second orbit) |
| 576 | 48 | four cosets of a two-dimensional period space; their quotient is an affine tetrahedron |

Both four-flat orbits come from affine Latin tables. The 576-set orbit comes from nonlinear tables. Thus even an audit that hits every *elementary* change and every *affine* competitor is not automatically valid: for a nonlinear minimal support, its complement misses that support while hitting every other inclusion-minimal support, in particular every elementary trade and every affine competitor. To see the latter assertion directly, no distinct support (minimal or otherwise) is contained in that minimal support, and its realizing table is unique. This does not say that this inefficient 16-cell bank is optimal; the [clean optimum is nine](https://github.com/eliottcassidy2000/math/blob/d871173f093802efe02dcfbccedb2622ff6e9f8b/research/split-witt-latin-constant-register-sharp-named-audit.md). It identifies the *whole* obstruction family for an arbitrary clean bank.

For example the nonlinear agreement set, in cell encoding x+4y+16z, can be
```
0 1 2 3 4 6 25 27 45 47 48 50 52 53 54 55
```
These 16 cells have four translation periods and affine span of size 32. On dividing by the period space, the four residual points span dimension three, so they are affinely independent. Via the [Latin direction dictionary](https://github.com/eliottcassidy2000/math/blob/5674357b8caf12527f1817ae8723f3a717742dad/research/split-witt-four-affine-directions-latin-hypercubes.md), each changed cell represents 16 named parent directions in Q₁₆. In particular inclusion-minimal audit obstructions need not be nearest neighbors in the physical metric.

## Symmetry and exact finite proof

The graph of F₀ in four symbol slots is the zero-sum subspace. Translations within this subspace, a common GL(2,2) on the four symbols, and permutations of the four slots fix that graph and send Latin graphs to Latin graphs (solving for any one slot is unique). On agreement sets the resulting action is exactly its linear-affine action on the parameter triples of that fixed graph; disagreement sets transform by complement. The replay uses translations in all six binary input bits, two generators of GL(2,2), and three adjacent swaps on the four slots. The last swap replaces the third input of the target graph by its output x+y+z. No nonlinear coordinate equivalence is assumed.

Sorting distinct support masks by cardinality and retaining a mask only if it contains no previously retained nonzero mask gives precisely the inclusion-minimal family. The replay then takes actual orbits and derives the geometry of their complements. Separately all affine competing tables are checked by trying three invertible binary 2×2 input maps and one output translation. This exhausts affine Latin tables because axis-line bijectivity is exactly invertibility of each of the three linear parts.

```js
function Q(l) {
 const N=4**l,A=new Uint8Array(N); A.fill(4);
 const mask=new Uint8Array(N*l);
 const lines=Array.from({length:N},(_,x)=>Array.from({length:l},(_,j)=>j*N+x-(x>>>(2*j)&3)*4**j));
 const D=new Map(); let n=0;
 function go(x) {
  if(x===N){let z=0n;for(let y=0;y<N;y++)if(A[y]!==((y&3)^((y>>2)&3)^(y>>4)))z|=1n<<BigInt(y);D.set(z,(D.get(z)??0)+1);return;}
  let used=0;for(const k of lines[x])used|=mask[k];
  for(let b=1;b<16;b<<=1)if(!(used&b)){
   for(const k of lines[x])mask[k]^=b;
   A[x]=Math.log2(b);go(x+1);
   for(const k of lines[x])mask[k]^=b;
  }
 }
 go(0);return D;
}

const D=Q(3);
const wt=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
const all=Array.from({length:64},(_,x)=>x),bit=x=>1n<<BigInt(x);
const M=[];
for(const v of [...D.keys()].filter(Boolean).sort((x,y)=>wt(x)-wt(y)))
 if(!M.some(u=>(u&v)===u))M.push(v);
if(M.length!==744||M.some(v=>D.get(v)!==1)||
 [...D.values()].reduce((a,b)=>a+b,0)!==55296)throw Error("minimal supports");
const gens=[];
for(let i=0;i<6;i++)gens.push(x=>x^(1<<i));
const gl=(x,a,b)=>((x&1)?a:0)^((x&2)?b:0);
for(const [a,b] of [[1,3],[2,3]])gens.push(x=>gl(x&3,a,b)|(gl(x>>2&3,a,b)<<2)|(gl(x>>4,a,b)<<4));
gens.push(x=>(x&48)|((x&3)<<2)|(x>>2&3),x=>(x&3)|((x>>2&3)<<4)|((x>>4)<<2),
 x=>(x&15)|(((x&3)^(x>>2&3)^(x>>4))<<4));
function act(v,p){let u=0n;for(const x of all)if(v&bit(x))u|=bit(p(x));return u;}
const maps=[];
for(let a=1;a<4;a++)for(let b=1;b<4;b++)if(a!==b)maps.push([0,a,b,a^b]);
const affine=new Set();
for(const f of maps)for(const g of maps)for(const h of maps)for(let c=0;c<4;c++){
 let d=0n;
 for(const x of all){
  const a=x&3,b=x>>2&3,z=x>>4;
  if((f[a]^g[b]^h[z]^c)!==(a^b^z))d|=bit(x);
 }
 affine.add(d);
}
const left=new Set(M), summary=[];
while(left.size){
 const root=left.values().next().value, q=[root];left.delete(root);
 for(let j=0;j<q.length;j++)for(const p of gens){
  const u=act(q[j],p);if(left.delete(u))q.push(u);
 }
 const R=all.filter(x=>!(root&bit(x))), Rset=new Set(R), span=new Set([0]);
 for(const x of R){const y=x^R[0];if(!span.has(y))for(const z of [...span])span.add(z^y);}
 const periods=all.filter(s=>R.every(x=>Rset.has(x^s))).length;
 summary.push([q.length,wt(root),span.size,periods,q.filter(x=>affine.has(x)).length]);
}
summary.sort((a,b)=>a[0]-b[0]);
const target=[[24,8,64,8,0],[48,48,16,16,48],[96,48,16,16,96],[576,48,32,4,0]];
if(JSON.stringify(summary)!==JSON.stringify(target))throw Error(JSON.stringify(summary));
```

This is a finite reconstruction obstruction for named reads, not a cross-prime comparison.
