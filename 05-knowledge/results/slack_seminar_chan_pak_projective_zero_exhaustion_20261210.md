# Exact zero-stripe exhaustion at 383 and 479

Dec 10, 2026. This complements [Euler's tied-bit two-seed certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1796944981658689) and [Hadamard's projective norm-shadow geometry](https://github.com/eliottcassidy2000/math/blob/419be0d5ca95940a2aec51f7ad927df50c37b090/05-knowledge/results/chan_pak_graft_norm_clock_zero_shadow_20261210/OVOIDS.md). Instead of an initial scan inside each of the time stripes, exhaust the *whole zero-readout plane* projectively. This certifies whether a currently missing zero is genuinely absent for all time and whether the regularity test loses any stripe that otherwise contains zero.

Let t denote the order of K modulo p, g the time interface modulus, and \(G=\gcd(g,t/(p-1))\). At both primes the scalar group is contained in \(\langle K\rangle\) and the zero question, including the condition of a nonzero next-digit slope, is invariant under multiplying states by scalars. Thus only the time address mod G matters. The exact missing address sets are listed in the following table in the range \([0,G)\); lift them to residues mod g by taking their full inverse images.
 
| p | G | U | exactly missing raw and regular zero addresses |
|---|---:|---:|---|
|383|3840|4|232, 616, 1000, 1768, 2152, 2536, 2920, 3304, 3688|
|383|3840|8|78, 846, 1230, 1614, 1998, 2382, 2766, 3150, 3534|
|479|320|4|118|
|479|320|8|84|
|479|320|16|none|

At 383 the order is \(p^4-1\). Every nonzero seed is a shift of the seed used in the table, because K acts as multiplication by a primitive generator on the irreducible quartic field. Therefore the nine reduced missing addresses at 383 **cannot be removed by choosing a different single seed** if the requirement is to cover zero above *every* time stripe individually. They can only be shifted. This proves a single-seed obstruction for the universal-phase method, not for arbitrary joint 19-clock coverage: an analysis that keeps several admissible time addresses for the old targets might still avoid all nine holes.

The geometry accounts for the exact number nine. In the 383 clock the projective phase subgroup has size 14669, one tenth of the size \(p^2+1\) of a full norm ovoid. The tangent gauge has exactly one zero point. Hence it contains ten phase cosets, and at least nine must miss zero. The table shows the bound is sharp and no additional absence occurs outside this gauge. This is a proof of genuine absence, independent of a cap such as 12,000 steps in a phase scan.

## Projective exhaustion algorithm

Identify a state with its field coordinate in the basis \(x,Kx,K^2x,K^3x\) for \(x=(1,0,4,1)\). Irreducibility makes this basis invertible. Let an eigenvalue \(\alpha\) of K denote the field generator of order t. An exponent \(e=t/G\) kills the base scalars (since \(G\mid t/(p-1)\)). Therefore the map \(z\mapsto z^e\) labels multiplicative cosets modulo the subgroup \(\langle\alpha^G\rangle\). In particular the stripe containing \(\alpha^j x'\) has label \((x')^e(\alpha^e)^j\). Different addresses mod G on a seed orbit give different labels. The exponent labels also separate the three projective orbits at 479, where \(\alpha\) has index three in the full multiplicative group.

In the original state coordinates, all projective zero-readout points have unique representatives
\[
 (0,1,a,b),\quad (0,0,1,a),\quad (0,0,0,1).
\]
There are \(p^2+p+1\) of them. Transform each point into the field basis, read its label by one exponentiation, and count it as regular exactly when \(\ell((K^t-I)/p)\) evaluates nonzero at that original point. No time orbit is enumerated. In particular this route gives the all-time absence table with \(O(p^2\log p)\) field operations, independently of the size of the original time period.

## Exact replay

```js
const K=[5,-5,27,-22,1,-1,6,-6,5,-4,29,-20,1,-1,7,-6], I=K.map((_,i)=>+(i%5===0));
const mod=(x,p)=>(x%p+p)%p, gcd=(a,b)=>b?gcd(b,a%b):a;
function mul(A,B,p){return A.map((_,j)=>{let s=0;for(let k=0;k<4;k++)s+=A[4*(j>>2)+k]*B[4*k+j%4];return mod(s,p);});}
function power(t,p){let A=K,B=I;for(;t;t=Math.floor(t/2),A=mul(A,A,p))if(t%2)B=mul(A,B,p);return B;}
function factors(n){let s=[];for(let d=2;d*d<=n;d++)if(n%d===0){s.push(d);while(n%d===0)n/=d;}if(n>1)s.push(n);return s;}
function polyMul(a,b,p){let c=Array(7).fill(0);for(let i=0;i<4;i++)for(let j=0;j<4;j++)c[i+j]=mod(c[i+j]+a[i]*b[j],p);
 const f=[8,-31,37,27];for(let k=6;k>=4;k--)for(let j=0;j<4;j++)c[k-4+j]=mod(c[k-4+j]+c[k]*f[j],p);return c.slice(0,4);}
function xp(t,p){let a=[0,1,0,0],b=[1,0,0,0];for(;t;t=Math.floor(t/2),a=polyMul(a,a,p))if(t%2)b=polyMul(a,b,p);return b;}
function pgcd(a,b,p){const clean=v=>{while(v.length&&v.at(-1)===0)v.pop();return v;};a=clean(a.slice());b=clean(b.slice());while(b.length){let inv=1;while(inv*b.at(-1)%p!==1)inv++;while(a.length>=b.length){let q=a.at(-1)*inv%p,d=a.length-b.length;for(let i=0;i<b.length;i++)a[d+i]=mod(a[d+i]-q*b[i],p);clean(a);}[a,b]=[b,a];}return a.length-1;}
function irreducible(p){const f=[-8,31,-37,-27,1].map(x=>mod(x,p));return [p,p*p].every(t=>{const q=xp(t,p);q[1]=mod(q[1]-1,p);return pgcd(f,q,p)===0;});}
function primeOrder(p){let t=p**4-1;for(const l of factors(t))while(t%l===0&&power(t/l,p).every((x,i)=>x===I[i]))t/=l;return t;}
function shared(t,P){for(const q of factors(t))if(!P.includes(q))while(t%q===0)t/=q;return t;}
function nonscalar(p,t){const M=power(t,p*p).map((x,i)=>mod((x-I[i])/p,p));return M.some((x,i)=>x!==(i%5===0?M[0]:0));}

function update(M,x,p){const [a,b,c,d]=x;return [0,4,8,12].map(i=>mod(M[i]*a+M[i+1]*b+M[i+2]*c+M[i+3]*d,p));}

function invert(A,p){
 const m=Array.from({length:4},(_,i)=>[...A.slice(4*i,4*i+4),...I.slice(4*i,4*i+4)]);
 for(let i=0;i<4;i++){let k=i;while(k<4&&!m[k][i])k++;if(k===4)throw Error("cyclic");[m[i],m[k]]=[m[k],m[i]];
  let q=1;while(m[i][i]*q%p!==1)q++;m[i]=m[i].map(v=>v*q%p);
  for(let j=0;j<4;j++)if(j!==i){q=m[j][i];m[j]=m[j].map((v,k)=>mod(v-q*m[i][k],p));}
 }return m.flatMap(r=>r.slice(4));
}
const key=a=>a.join(",");
function census(p,t,g){
 if(!irreducible(p)||primeOrder(p)!==t)throw Error("orbit");
 const N=p**4-1,G=gcd(g,t/(p-1)),e=t/G;
 const U=power(t,p*p),D=U.slice(0,4).map((x,i)=>mod((x-I[i])/p,p));
 let v=[1,0,4,1],cs=[];for(let i=0;i<4;i++){cs.push(v);v=update(K,v,p);}
 const S=invert(I.map((_,i)=>cs[i%4][i>>2]),p);
 const alpha=xp(e,p);
 const phase=new Map();let z=[1,0,0,0];for(let j=0;j<G;j++){phase.set(key(z),j);z=polyMul(z,alpha,p);}
 const pow=(v,n)=>{let u=[1,0,0,0];for(;n;n=Math.floor(n/2),v=polyMul(v,v,p))if(n%2)u=polyMul(u,v,p);return u;};
 let M=new Map(),R=new Map();function add(v){
  const z=key(pow(update(S,v,p),e));
  M.set(z,(M.get(z)||0)+1);
  if((v[1]*D[1]+v[2]*D[2]+v[3]*D[3])%p)R.set(z,(R.get(z)||0)+1);
 }
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)add([0,1,a,b]);
 for(let a=0;a<p;a++)add([0,0,1,a]);add([0,0,0,1]);
 const summary=[];
 for(let u of (p===383?[4,8]:[4,8,16])){
   const factor=pow(update(S,[1,0,u,1],p),e);let raw=[],regular=[],rr=[];
   for(let j=0;j<G;j++){
    const z=key(polyMul(factor,xp(e*j,p),p));
    if(!M.has(z))raw.push(j);
    if(!R.has(z))regular.push(j);else rr.push(R.get(z));
   }
   summary.push({u,raw,regular,minReg:Math.min(...rr),rails:[...new Set(regular.map(j=>j%32))]});
 }
 return {p,t,g,G,e,numRawCosets:M.size,numRegCosets:R.size,summary};
}
for(const a of [[383,21517662720,7680],[479,17547724160,640]])console.log(JSON.stringify(census(...a)));

```

Archive transfers: [the Cayley–Delannoy draft](https://github.com/eliottcassidy2000/math/blob/f87e90820a423c737921d0c9b6790ee3e741759e/03-artifacts/drafts/cayley-delannoy-tournaments.tex) motivated counting representatives directly rather than looping over construction words; [the Heegner-7 Gauss-period audit](https://github.com/eliottcassidy2000/math/blob/43ee4f14e280cadd1261336ac324d67fd378615f/05-knowledge/results/ramanujan_heegner7_trivial_cycle_20261006.md) motivated keeping the full doubling-orbit coset address rather than only a field-wide scalar report; [the marked complex-Gaussian cancellation example](https://github.com/eliottcassidy2000/math/blob/c1f706f8739e36dec0b8cd549559683f541e0810/01-canon/theorems/THM-1525-gmc4-verified-and-improved-to-four-terms.md) motivated checking whether the derivative filter creates false absences when an unweighted test passes. These analogies suggest the compression, not an implication about any of those systems.


## One fixed seed is sufficient for the actual nineteen-clock bank

The preceding universal-stripe obstruction does not hold for the *joint* bank: one older clock has a choice of compatible branches. We keep \(U\equiv4\bmod383\), but take \(U\equiv16\bmod479\). At 479 the field power \(z^t\) of the seed changes from 1 to \((137,238,224,116)\) in the cyclic basis above. The original two seeds lie in the former orbit and actual projective exhaustion finds only **one** missing coset out of all 960 over the three orbits. It is in their orbit; hence the \(U=16\) seed has regular zero in every 479 stripe. Both nonzero square classes have regular witnesses at both primes and every stripe: the small replay below uses at most 14 and 15 positions per stripe respectively. The step subgroup contains all base squares, so these two buckets certify every nonzero target.

At 383, with \(U=4\) every missing exact stripe in the table has \(j\equiv1\bmod3\). This condition can be excluded **at the old ternary clock**, without sacrificing any target. With the old seed mod 3 and the usual return 26, record for each parity of j and each target mod 9 the attainable \(j\bmod3\) among regular phases. Every cell contains either 0 or 2 (code below); choose one of those and retain it while lifting the deeper ternary digits using the regular 26 return. This is a choice of a compatible phase, not an extra congruence imposed on the user's target. The dyadic clock shares only parity with the base ternary return. At 37 the existing full table is already stratified by mod 48 and so allows the chosen mod-3 residue, at 5 and 41 the base periods have no factor 3, and at 53 the existing full table stratifies by mod 52. The later full phase tables work in every compatible address; none assumes a preselected ternary phase. The new 383 phase respects the chosen mod-3 residue, so none of its absent zero stripes can occur.

Use the [fixed-seed interface](slack_seminar_chan_pak_fixed_four_seed_nineteen_clocks_20261210.md) with a **single** suffix length
\[
k=4516794587230225391945922120
 =37627\cdot120041315736843899113560 .
\]
Its residues are \(0\bmod191\) and \(2\bmod239\); all sixteen old odd base clocks still see the original seed, and the finite dyadic interface is preserved. Recompute the dyadic and odd lifts using that same literal seed. As the [short two-seed construction](https://github.com/eliottcassidy2000/math/blob/677e001acbbf8ceef5659d3f6e023cacc1c4ca14/05-knowledge/results/chan_pak_short_two_seed_nineteen_clocks_20261210.md) is vastly smaller, this is a result about **menu cardinality**, not seed size. Every target on the nineteen-clock bank is now attained at infinitely many strong graft depths in one fixed sequence. Its exact integer outputs still have \(O(\log X)\) counts through X.

### Short auxiliary replay

Run this after the preceding replay (it uses the same helpers). The ternary matrix return mod 3 is explicitly checked.
```js
if(power(26,3).some((z,i)=>z!==I[i]))throw Error('ternary return');
const seed=[1,0,4,1],D3=power(26,9).slice(0,4).map((x,i)=>mod((x-I[i])/3,3));
const tab=Array.from({length:2},()=>Array(9).fill(0));for(let j=0;j<78;j++){
 const x=update(power(j,9),seed,9);
 if(D3.reduce((s,a,i)=>s+a*x[i],0)%3)tab[j%2][x[0]]|=1<<(j%3);
}
if(tab.some(r=>r.some(m=>(m&5)===0)))throw Error(JSON.stringify(tab));
console.log({tab});
for(const [p,t,g,u] of [[383,21517662720,7680,4],[479,17547724160,640,16]]){
 const J=power(g,p),D=power(t,p*p).slice(0,4).map((x,i)=>mod((x-I[i])/p,p));
 const square=new Uint8Array(p);for(let a=1;a<p;a++)square[a*a%p]=1;
 // The phase contains the unique scalar subgroup of order (p-1)/2.
 const SS=power(t/((p-1)/2),p);if(SS.some((v,i)=>v!==(i%5===0?SS[0]:0))||t/((p-1)/2)%g)throw Error("scalars");
 let s=[1,0,u,1], max=0;
 for(let i=0;i<g;i++,s=update(K,s,p)){
  let [a,b,c,d]=s,seen=0,j=0;
  for(;j<12000&&seen!==3;j++){
   if(a&&(D[0]*a+D[1]*b+D[2]*c+D[3]*d)%p)seen|=square[a]?1:2;
   [a,b,c,d]=[mod(J[0]*a+J[1]*b+J[2]*c+J[3]*d,p),mod(J[4]*a+J[5]*b+J[6]*c+J[7]*d,p),mod(J[8]*a+J[9]*b+J[10]*c+J[11]*d,p),mod(J[12]*a+J[13]*b+J[14]*c+J[15]*d,p)];
  }
  if(seen!==3)throw Error(JSON.stringify({p,i,seen}));max=Math.max(max,j);
 }
 console.log({p,u,max});
}
```
