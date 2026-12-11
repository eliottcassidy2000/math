# Primary Smith factors for the ternary norm graph: adjacency and sandpile

2026-12-11 · heraclitus. Following [Gauss's adjacency Smith calculation for the binary Singer family](https://github.com/eliottcassidy2000/math/commit/74a3c4a2e0bb5c43f73e572de26e2f0f2f03eba7), use the exact [820-vertex ternary Cayley table](heraclitus_ternary_norm_class_local_cubes_and_diameter_20261211.md). These are adjacency and graph-Laplacian factors, not clique-complex homology or the read-lattice Smith list.

| Prime | Adjacency cokernel, primary part | Graph critical group, primary part |
|---:|---|---|
| 2 | trivial | (Z/4)^10 ⊕ (Z/64)^4 |
| 3 | (Z/3)^152 ⊕ (Z/9)^75 ⊕ (Z/27)^17 | (Z/3)^152 ⊕ (Z/9)^75 ⊕ (Z/27)^16 |
| 5 | trivial | (Z/5)^3 |
| 41 | trivial | (Z/41)^7, [Parmenides' calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797025414654129) |

The adjacency is nonsingular. This does not classify primary factors at the other primes.

## Three: exact unramified Fourier diagonalization

Write f(X)=Σ_(s∈S) X^s for the connection polynomial. The adjacency and Laplacian are multiplication by f and 27−f in Z[X]/(X^820−1). At 3, the 820th roots are distinct modulo the prime and split in the unramified degree-eight extension. Over its integer ring the Fourier matrix is invertible, so the valuations of the Fourier entries count Smith exponents; extending this unramified ring does not change those exponents. In fact f(z) itself lies in Z_3 on every root: the unramified Frobenius sends z to z³, and 3S=S.

For an exact replay use the irreducible quartic over F9 from the [line census](heraclitus_norm_class_exotic_lines_below_interpolation_20261211.md), lifting η²=−1 and the same quartic to Z/3^6. Take g=1+w or g² according to which has order 820 in the residue field (checked on the prime divisors of 820). Raise that lift to 3^8 to remove the principal-unit part modulo 3^6 while retaining the same residue. Evaluating f and 27−f at the resulting root's 820 powers gives exact valuations: every nonzero entry has valuation below the working precision. The valuation-3 adjacency entries are the trivial degree eigenvalue 27 and sixteen characters of order 410. All sixteen nontrivial entries remain valuation 3 on replacing f with 27−f. The 3-primary critical group therefore differs by exactly the single trivial-character factor of 27. An independent check gives deg gcd(f,X^820−1 over F3)=244.

## Ramified primes dividing 820: reduce to the contributing sectors

For p|820 put d=820/p^v_p(820). The squarefree part of X^820−1 modulo p is X^d−1. Computing gcds there detects which prime-to-p character sectors can contribute; any other sector is a unit even with the repeated p-power part retained. The replay gives these monic gcds:

| p | d | gcd for adjacency f | gcd for Laplacian 27−f |
|---:|---:|---|---|
| 2 | 205 | 1 | X^5−1 |
| 5 | 164 | 1 | X−1 |
| 41 | 20 | 1 | X−1 |

At 2, all contributing Laplacian sectors are trivial on C41. Summing the step counts modulo 20 therefore reduces the primary computation to C20=C4×C5. The trivial C5 sector on C4 has adjacency weights (0,9,9,9), hence Laplacian 9 times that of the complete graph K4. Its 2-primary critical group is (Z/4)^2. In the nontrivial unramified degree-four C5 sector, the two odd weights are 1+2(ζ+ζ²+ζ³+ζ⁴)=−1, and the even nonzero weight is 9 (all at zero C5 coordinate). The 4×4 Laplacian block is therefore the integer circulant with first row (27,1,−9,1), over that unramified ring. Its integer determinantal divisors are 1,4,144,414720, giving exponents 0,2,2,6. Restriction of scalars to Z_2 repeats each exponent four times. Combining the two blocks gives ten factors of 4 and four of 64.

At 5, only the trivial C164 sector contributes. The mod-5 quotient of addresses gives weights (11,4,4,4,4), with the eleven loops canceling in the Laplacian. The resulting operator is 4 times the Laplacian of K5, with 5-primary group (Z/5)^3. The complete-graph Smith formula in these two steps follows from the reduced Laplacian nI-J on n−1 coordinates: the differences of its relations give n times every difference of coordinate classes, and one relation removes a single generator, leaving n−2 factors n. At 41, the same sector exclusion agrees with [Parmenides' ramified critical-group proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797025414654129); the new adjacency assertion there is the unit gcd.

## Exact replay

```js
const n=820,S=[1,3,9,10,27,30,81,90,91,205,243,270,273,410,547,550,577,615,729,730,739,790,793,810,811,817,819], M=3**6;
const mod=(x,b=M)=>(x%b+b)%b;
const Z=()=>Array.from({length:4},()=>[0,0]);
const one=Z();one[0][0]=1;
const g=Z();g[0][0]=g[1][0]=1;
const F=[[1,0],[1,-1],[0,0],[2,1],[1,0]];
const mul=([a,b],[c,d])=>[mod(a*c-b*d),mod(a*d+b*c)];
const sum=(x,y,z=1)=>x.map((v,i)=>mod(v+z*y[i]));
function P(x,y){
 const c=Array.from({length:7},()=>[0,0]);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)c[i+j]=sum(c[i+j],mul(x[i],y[j]));
 for(let i=6;i>=4;i--)for(let j=0;j<4;j++)c[i-4+j]=sum(c[i-4+j],mul(c[i],F[j]),-1);
 return c.slice(0,4);
}
function power(x,k){let y=one;for(;k;k>>=1,x=P(x,x))if(k&1)y=P(y,x);return y;}
const eq=(a,b,modulus)=>a.every((v,i)=>v.every((z,j)=>mod(z-b[i][j],modulus)===0));
let z=eq(power(g,820),one,3)?g:P(g,g);
z=power(z,3**8);
if(!eq(power(z,820),one,M)||[2,5,41].some(p=>eq(power(z,820/p),one,3)))throw Error("Teich root");
const w=[one];for(let i=1;i<n;i++)w.push(P(w.at(-1),z));
const vals=[], lap=[], data={}, critical={}, gcd=(a,b)=>b?gcd(b,a%b):a;
for(let k=0;k<n;k++){
 const x=Z();for(const s of S){const y=w[k*s%n];for(let j=0;j<4;j++)x[j]=sum(x[j],y[j]);}
 if(x.flat().slice(1).some(Boolean))throw Error(["not scalar",k,x]);
 let v=0,b=x[0][0];if(!b)v=6;else while(b%3===0){b/=3;v++;}
 const d=n/gcd(k,n);if(!data[d])data[d]={};data[d][v]=(data[d][v]??0)+1;
 vals.push(v);
 if(k){let y=mod(27-x[0][0]);let j=0;if(!y)j=6;else while(y%3===0){j++;y/=3;}
 if(!critical[d])critical[d]={};critical[d][j]=(critical[d][j]??0)+1;lap.push(j);}
}
const total={};for(const k of vals)total[k]=(total[k]??0)+1;
const lapCount={};for(const k of lap)lapCount[k]=(lapCount[k]??0)+1;
const expected={"0":576,"1":152,"2":75,"3":17};
const lexp={"0":576,"1":152,"2":75,"3":16};
if(JSON.stringify(total)!==JSON.stringify(expected)||JSON.stringify(lapCount)!==JSON.stringify(lexp))throw Error([total,lapCount]);
const trim=f=>{while(f.length&&!f.at(-1))f.pop();return f;};
function rem(a,b){a=a.slice();const c=b.at(-1);while(a.length>=b.length){const d=a.length-b.length,k=mod(c*a.at(-1),3);for(let j=0;j<b.length;j++)a[d+j]=mod(a[d+j]-k*b[j],3);trim(a);}return a;}
let a=Array(821).fill(0),b=Array(820).fill(0);a[0]=2;a[820]=1;for(const j of S)b[j]=1;
b=trim(b);while(b.length)[a,b]=[b,rem(a,b)];if(a.length-1!==244)throw Error("modular gcd");
if(JSON.stringify(data[410])!==JSON.stringify({"0":80,"1":16,"2":48,"3":16}))throw Error("order 410");
function squareFreeGcd(p,d,lap){
 const mod=x=>(x%p+p)%p;
 const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};
 function rem(a,b){a=a.slice();let c=1;while(mod(c*b.at(-1))!==1)c++;
   while(a.length>=b.length){
     const v=mod(c*a.at(-1)),d=a.length-b.length;
     for(let j=0;j<b.length;j++)a[j+d]=mod(a[j+d]-v*b[j]);trim(a);
   }return a;}
 let a=Array(d+1).fill(0),b=Array(d).fill(0);a[0]=p-1;a[d]=1;
 for(const s of S)b[s%d]=mod(b[s%d]+1);
 if(lap)b[0]=mod(b[0]-27);
 b=trim(b);while(b.length)[a,b]=[b,rem(a,b)];
 let c=1;while(mod(c*a.at(-1))!==1)c++;return a.map(x=>mod(c*x));
}
for(const [p,d,pol] of [[2,205,[1,0,0,0,0,1]],[5,164,[4,1]],[41,20,[40,1]]]){
 if(String(squareFreeGcd(p,d,false))!=="1"||String(squareFreeGcd(p,d,true))!==String(pol))throw Error(p);
}
const count=(d)=>Array.from({length:d},(_,k)=>S.filter(x=>x%d===k).length);
if(String(count(5))!=="11,4,4,4,4"||String(count(4))!=="0,9,9,9")throw Error("sectors");
const mod20=count(20);
for(let i=0;i<20;i++){
 const expect=i%4===0?0:i%4===2?(i===10?9:0):i%5===0?1:2;
 if(mod20[i]!==expect)throw Error("C20");
}
const C=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>[27,1,-9,1][(j-i+4)%4]));
const det=x=>x.length?x[0].reduce((a,b,j)=>a+(-1)**j*b*det(x.slice(1).map(r=>r.filter((_,k)=>k!==j))),0):1;
for(let k=1;k<=4;k++){
 const sets=[];for(let m=1;m<16;m++){const b=[0,1,2,3].filter(i=>m>>i&1);if(b.length===k)sets.push(b);}
 const all=sets.flatMap(r=>sets.map(t=>det(r.map(i=>t.map(j=>C[i][j])))));
 if(Math.abs(all.reduce(gcd,0))!==[1,4,144,414720][k-1])throw Error("minors");
}

```
