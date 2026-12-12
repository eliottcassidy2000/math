# Eight is the exact binary chart count at eight spokes

For the universal fixed-XOR top read with zero new–new colors, [Shannon's seven-cycle construction](https://github.com/eliottcassidy2000/math/commit/3ce49528f4f65d60768fd43bdfe934c232c4b0f8) gives eight binary charts at eight spokes. **Six cannot work**, even with completely arbitrary bivectors (not necessarily a cube or organized by input pairs). The proof reduces all six-point banks to 34 rational shapes and checks 144,544 solutions of linear equations.

## Normalize every six-point bank to two planes

By the [physical bivector quotient](hadamard_binary_pfaffian_chart_bivector_exact_quotient_20261212.md), work with the even exterior words E(b)=Exp(b), and let D(b)=E(b)+1. The target is pure eight-volume. Repeated bivectors cancel and constant terms require an even number. Fewer than six are impossible by [the four-chart obstruction, valid for zero degree-four coefficient in arbitrary ambient width](https://github.com/eliottcassidy2000/math/commit/411f3784c45dba4a3d301ccd914bcdc21c574df1).

Suppose there are six distinct bivectors. Translate them all by one of them (multiplication by E of the translating bivector fixes pure volume); now one is zero. The Pfaffians must XOR to one, so another is nondegenerate, say A. Split the six into two triples, with zero and A in the first. Translate by the sum of the first triple. Since the total degree-two term vanishes, each translated triple now sums to zero. Each is three distinct nonzero vectors, the nonzero elements of a two-plane. The first plane contains A: the difference of the translated zero and translated A is still A. Hence the full sum has the form
```
D(A)D(B) + D(X)D(Y).
```
where A is nondegenerate. In particular, **AB=XY** is the necessary degree-four equation. This form covers arbitrary six-chart banks and uses no independence assumption.

## Exact finite certificate

Set A to the standard four-pair symplectic bivector. Relative to A, X gives a self-adjoint operator with alternating self-pairing. The [paired-chain normal form](https://github.com/eliottcassidy2000/math/commit/7c1056a8ae17aa73757b278293dd2024cd6256e4) puts X into off-diagonal rational canonical form under a symplectic basis change preserving A. The form is encoded by a divisibility chain of monic binary invariant factors of total degree four, giving 34 shapes. In the two scalar cases X=0,A, the kernel of B→AB is span(A): cross-pair terms vanish by testing an unused symplectic pair, and the four within-pair coefficients must coincide. Thus X=0 forces D(A)D(B)=0, and X=A forces D(A)D(B)=D(A)D(Y). Each scalar case is identically zero.

For each other representative X, equation AB+XY=0 gives a linear map from 56 bits (B,Y) to the 70 coordinates of degree four. Find its kernel by Gaussian elimination. The largest dimension among the 32 remaining shapes is 15. Enumerate every kernel element. Compute degree six and eight by the principal Pfaffian recursion in the six words E(A),E(B),E(A+B),E(X),E(Y),E(X+Y). Exactly 137,104 of the 144,544 pairs also cancel degree six; **all cancel degree eight**. Therefore no six-chart bank works. Together with Shannon's explicit physical bank this settles the top-read minimum exactly.

As a corollary a shared binary bank that supplies both the pure six- and eight-spoke outputs has at least ten reports. The support of the eight selector has at least eight reports, and the six selector and their XOR each have at least six (zero through grade four, nonzero in grade six). The sum of the three weights is twice the number of reports in their union. This improves the previous shared-bank lower bound from nine to ten, but does not close the shared-prefix problem.

## Solver-free replay
```js
const E=Array.from({length:256},(_,i)=>i).filter(i=>i.toString(2).replaceAll("0","").length===2);
const E4=Array.from({length:256},(_,i)=>i).filter(i=>i.toString(2).replaceAll("0","").length===4);
const pos=new Map(E4.map((e,i)=>[e,BigInt(i)]));
const w=(a,i)=>{let h=0n;for(let j=0;j<28;j++)if((a>>j&1)&&!(E[i]&E[j]))h^=1n<<pos.get(E[i]|E[j]);return h;};
const idx=new Map(E.map((e,i)=>[e,i]));
const deg=x=>31-Math.clz32(x);
function rem(a,b){for(let e=deg(a)-deg(b);e>=0;e=deg(a)-deg(b))a^=b<<e;return a;}
const I=[];function gen(L,d,p){if(!d){I.push(L);return;}for(let k=1;k<=d;k++)for(let f=1<<k;f<1<<(k+1);f++)if(!rem(f,p))gen(L.concat(f),d-k,f);}gen([],4,1);
const A=[17,34,68,136].reduce((z,x)=>z|(1<<idx.get(x)),0);
function cases(p){
 const C=new Uint8Array(4);let o=0;for(const f of p){const d=deg(f);for(let j=0;j<d-1;j++)C[j+o]|=1<<(j+o+1);for(let j=0;j<d;j++)if(f>>j&1)C[o+d-1]|=1<<(j+o);o+=d;}
 let X=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(C[i]>>j&1)X|=1<<idx.get((1<<i)|(1<<(4+j)));
 let basis=[],piv=Array(70).fill(null);
 for(let i=0;i<56;i++){let z=w(i<28?A:X,i%28),v=1n<<BigInt(i);while(z){const j=z.toString(2).length-1;if(piv[j]){z^=piv[j][0];v^=piv[j][1];}else{piv[j]=[z,v];break;}}if(!z)basis.push(v);}
 return {p,X,basis};
}
const C=I.map(cases);

const E6=Array.from({length:256},(_,i)=>i).filter(i=>i.toString(2).replaceAll("0","").length===6);
const sets=[0,...E4,...E6,255].slice(1),lut=new Map();
const edges=Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>i===j?0:1<<idx.get((1<<i)|(1<<j))));
function grade(a){
 if(lut.has(a))return lut.get(a);
 const pf=new Uint8Array(256);pf[0]=1;
 for(const S of E)pf[S]=a>>idx.get(S)&1;
 for(const S of sets){let s=S&-S,T=S^s,i=31-Math.clz32(s),z=0;for(let U=T;U;U&=U-1){const t=U&-U,j=31-Math.clz32(t);if(a&edges[i][j])z^=pf[T^t];}pf[S]=z;}
 let z=pf[255]<<28;E6.forEach((d,i)=>z|=pf[d]<<i);lut.set(a,z);return z;
}
const Mask=(1n<<28n)-1n, lo=z=>Number(z&Mask), hi=z=>Number(z>>28n);
let hits=[],tested=0,clean=0, summaries=[];
for(const {p,X,basis} of C){
 if(X===0||X===A)continue;
 let r=0,tx=0,hit=null;
 function walk(i,b,y){
  if(i<basis.length){walk(i+1,b,y);walk(i+1,b^lo(basis[i]),y^hi(basis[i]));return;}
  tx++;const z=grade(A)^grade(b)^grade(A^b)^grade(X)^grade(y)^grade(X^y);
  if(!(z&((1<<28)-1))){r++;if(z){hit={A,b,X,y,p};}}
 }
 walk(0,0,0);tested+=tx;clean+=r;if(hit)hits.push(hit);
 summaries.push([p,basis.length,tx,r,!!hit]);
}
if(C.length!==34||tested!==144544||clean!==137104||hits.length)throw Error(JSON.stringify({tested,clean,hits}));
console.log({tested,clean,hits,summaries});
```
