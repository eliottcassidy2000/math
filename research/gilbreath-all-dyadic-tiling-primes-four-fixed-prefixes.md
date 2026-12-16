# Four fixed physical prefixes price every dyadic width-eight tiling prime

**Theorem.** For every prime at which D={1,...,8} multiplicatively tiles the nonzero wheel, one of four fixed, admissible, both-first-hit width-eight prefixes has exact minimum full continuation count (p-1)/8-1. The same chosen prefix can be used physically without any p-dependent rescaling, and each proper subset passes every wheel. This includes non-eighth-power-transversal tiling primes. It does **not** assert the same minimum over all possible prefix ratios, or realize consecutive primes.

This combines [Lagrange's early/late split classification](https://github.com/eliottcassidy2000/math/blob/9b102b423b712675bef63a1335f8d0162dc15def/research/gilbreath-width-eight-two-dyadic-tiling-shapes.md), the [fixed-prefix transversal argument](https://github.com/eliottcassidy2000/math/blob/6a496ac7ec5dbfc82d7e8bddf8603d5087bd37d2/research/gilbreath-59-26-fixed-prefix-all-eighth-power-wheels.md), and the [both-first-hit gate](https://github.com/eliottcassidy2000/math/blob/170ef722dcb1eab58bbfd0f658b3e86e82dd47ad/research/gilbreath-full-only-wheel-heights-with-both-first-hits.md).

## The four-row table

Let a,b,c,d be dyadic logs of 2,3,5,7, respectively, r=v2(a), and W=2^(r+2). In the late shape the logs b,c,d match j a, k a, l a modulo W, where j,j+1,k,l are a permutation of 0,1,2,3. The wrap j=3 cannot occur. The extra distances counting back from the end of the 16-gap prefix are E_i = 8(C+5K)+i C+floor(i/2)K, 1<=i<=8. The table identifies two that have equal log modulo the **highest active split modulus**. The common scale S multiplies both primitive entries C,K to get their actual values.

| Shape or matching | C:K | S | i,j for E_i/E_j | Ratio |
|---|---|---:|---|---|
| All early; also late (0,3,2) | 59:26 | 1430 | 4,3 | 360/343 |
| Late (0,2,3) | 53:62 | 910 | 3,2 | 5^5 / (2^10·3) |
| Late (2,1,0) | 53:62 | 910 | 4,2 | 3^3·5 / 2^7 |
| Late (1,0,3) or (1,3,0) | 241:229 | 10 | 8,3 | 81/70 |
| Late (2,0,1) | 79:40 | 70 | 8,2 | 56/45 |

Early: differences {c-b,d-b} are {2a,3a} modulo W. The log of 360/343 is 3a+2b+c−3d = 3a+(c-b)-3(d-b), hence zero mod W, the top active modulus. This extends that same prefix to *all* early shapes, even where there is no eighth-power transversal.

Late: let the top split occur at s+1. Write b=j a+B, c=k a+C', d=l a+D'. Then each of B,C',D' has valuation s, so each is 2^s modulo 2^(s+1). Therefore the log of 2^A 3^B0 5^C0 7^D0 vanishes at the top modulus whenever
```
A + j B0 + k C0 + l D0 = 0,       B0 + C0 + D0 = 0 mod 2.
```
Apply this to the table exponent vectors (3,2,1,-3), (-10,-1,5,0), (-7,3,1,0), (-1,4,-1,-1), (3,-2,-1,1). The test works unchanged after multiplying all logs by a common odd unit. No density or equidistribution assumption is needed for the conclusion.

## The exact count

Write p=8n+1. Except at 17, the selected prefix has 17 distinct addresses including zero. For p>13932 distinctness follows from the primitive span, since each physical scale is invertible. The replay verifies the smaller tiling primes. The full 8-step block at the end of the prefix supplies one entire multiplicative tile. By dilation of an exact multiplicative tiling, take that tile as one of its translates and omit it, so n−1 full continuations suffice.

A hypothetical n−2 cover has exactly enough incidences after removing the prefix and thus must be disjoint on the complement. Add the full old tile and the eight extra singleton addresses. This partitions the nonzero wheel into multiplicative tiles plus the eight extras. At each of the three active dyadic levels the tile Fourier sum vanishes; hence the extras' Fourier sum also vanishes, since the whole nonzero wheel sum is zero. Reflecting distances about the seam changes every log by the same phase, so the collision in the table is unchanged. At each of the three vanishing levels the occupied prefixes of the extra logs must split into two nonempty equally counted branches. Starting with eight positions, after three such doublings there must be eight distinct residues at the last split modulus. The table forces a collision there: contradiction. Fewer than n−2 are already excluded by cardinality. At p=17 the first stem has 11 distinct addresses and a single full step of residue 4 completes it, so the same formula holds.

## Physical lifting without changing the stem

The four scaled stems have C positive, C<3K, C≡K≠0 mod 3, K divisible by 10 and F divisible by 210. They are admissible by direct tests at primes <=17. At any n−1 selected residues choose each third letter t by CRT to give the required mark C+tK at p, t≡2 mod 3, and mark 0 on every other relevant prime where K is invertible. A relevant prime is at most 17+8(n−1); larger primes cannot fill. At any other prime dividing K the added mark is C independent of t; if C vanishes that wheel adds no cells. Otherwise the entire union has at most 25 residues, since all rows give the same full block there. The chosen scales have no such odd divisor <=23 except 3, where K is a unit and the full phase is already correct. Thus all other wheels remain admissible. Take positive CRT lifts high enough to make G=C+tK>2F. The fixed prefix is not enlarged. Exact minimality verifies every deletion at the active prime.

## Replay

Checks every smaller tiling prime, examples of the nontransversal split patterns, the fixed stems' relevant small moduli and the explicit completion at 17. The remaining primes are covered by the algebraic proof.
```js
function modpow(x,n,p){let r=1;while(n){if(n%2)r=r*x%p;x=x*x%p;n=Math.floor(n/2);}return r;}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;}
function data(p){
 let h=0,q=p-1;while(q%2===0){h++;q/=2;}if(h<3)return null;
 let g;for(g=2;modpow(g,(p-1)/2,p)!==p-1;g++);
 const root=modpow(g,q,p),D=new Map;let w=1;
 for(let i=0;i<(1<<h);i++){D.set(w,i);w=w*root%p;}
 const e=Array.from({length:8},(_,i)=>D.get(modpow(i+1,q,p)));
 const lev=[];
 for(let j=1;j<=h;j++){
  const m=1<<j,c=new Map;
  for(const x of e){const k=x%m;c.set(k,(c.get(k)??0)+1);}
  if([...c].every(([k,v])=>v===c.get(k^(m>>1))))lev.push(j);
 }
 return {p,e,h,lev};
}function kind(E,h){
 const M=2**h,v2=x=>{x=(x%M+M)%M;if(!x)return h;let j=0;while(x%2===0){j++;x/=2;}return j;};
 const [a,b,c,d]=[E[1],E[2],E[4],E[6]],r=v2(a);if(r+2>h)return null;
 const H=2**r,W=4*H,V=[b,(a+b)%M,c,d];
 if(new Set(V.map(x=>x%W)).size!==4)return null;
 if(!V.every(x=>x%H===b%H))return null;
 if(b%H)return {kind:"early",levels:[v2(b)+1,r+1,r+2]};
 const T=[0,a,2*a%M,3*a%M],q=V.map(x=>v2(x-T.find(t=>t%W===x%W)));
 if(!q.every(x=>x===q[0])||q[0]===h)return null;
 return {kind:"late",levels:[r+1,r+2,q[0]+1]};
}

const W=[[59,26,1430,4,3],[53,62,910,3,2],[241,229,10,8,3],[79,40,70,8,2]];
function addresses(B,Csf){ const [C,K,S]=B;const f=C+5*K;return [0,...Array.from({length:8},(_,j)=>(j+1)*f*S),...Array.from({length:8},(_,j)=>(8*f+(j+1)*C+Math.floor((j+1)/2)*K)*S)];}
function inspect(p){
 const D=data(p);if(!D)return null;const R=kind(D.e,D.h);if(!R)return null;
 let idx=0;
 if(R.kind==="late"){
  const r=R.levels[0]-1,t=2**(r+2),A=D.e[1], j=[D.e[2],D.e[4],D.e[6]].map(z=>[0,1,2,3].find(i=>i*A%t===z%t));
  idx=j[0]===0?(j[1]===2?1:0):j[0]===1?2:j[1]===0?3:1;
 }
 let stem=W[idx], P=addresses(stem),S=new Set(P.map(x=>x%p));const jj=R.kind==='late'&&idx===1&&D.e[2]%(2**(R.levels[1]))===(2*D.e[1])%(2**(R.levels[1])); const [i,j]=jj?[4,2]:stem.slice(3);
 const x=P[8+i]%p,y=P[8+j]%p;
 const h=D.h,M=2**R.levels[2],J=new Map();let g=2;while(modpow(g,(p-1)/2,p)!==p-1)g++;let q=(p-1)/2**h,root=modpow(g,q,p),u=1;for(let i=0;i<2**h;i++){J.set(u,i);u=u*root%p;}
 return [p,idx,S.size,J.get(modpow(x,q,p))%M===J.get(modpow(y,q,p))%M];
}
const cases=[];for(let p=17;p<=13932;p+=8)if(prime(p)){let r=inspect(p);if(r)cases.push(r);}
const ex=[17,3617,48049,61441,144737,488417,1566049,1768321].map(inspect);
const small=W.map(([C,K,S])=>{const P=addresses([C,K,S]);return {C:C*S,K:K*S, span:P.at(-1), bad:[2,3,5,7,11,13,17].filter(p=>new Set(P.map(x=>x%p)).size===p), noZero:[19,23].filter(p=>K*S%p===0&&C*S%p!==0)};});
if(cases.some(([p,idx,n,eq])=>!eq||n!==(p===17?11:17)))throw Error(JSON.stringify(cases));
if(ex.some(z=>!z||!z[3]))throw Error('late or early replay');
if(small.some(z=>z.bad.length||z.noZero.length||z.C>=3*z.K||(z.C+5*z.K)%210||z.K%10||z.K%3===0||z.C%3!==z.K%3))throw Error('physical stem');
const at17=new Set([...addresses(W[0]).map(x=>(17-x%17)%17),...Array.from({length:8},(_,j)=>4*(j+1)%17)]);
if(at17.size!==17)throw Error('17 completion');
console.log(cases,ex,small);
```
