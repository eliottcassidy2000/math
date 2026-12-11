# Elliptic cohomology coordinates for the Orevkov row solver

The sparse square-parameter row solve in [the earlier projective certificate](https://github.com/eliottcassidy2000/math/commit/ef818ca01c2e8aa05a5983ee709ab99e3deb6271) can be read as a test for exact differentials on just one elliptic curve. This both explains why the number of compatibility tests jumps at 3-divisibility and provides a second method of reading all six rows. The finite table below excludes only the indicated boundary cases of [Adachi's `S(e)` with e=2 mod 3](https://hexagonmath.org/pdf/2612.01005v1#page=32), not the full family or the planar Jacobian conjecture.

## One cyclic cover for all degrees

Work in characteristic zero after setting x≠0, and splitting the necessary roots over an algebraic closure. Set
```
v³ = xu²−1,
ω_k(F) = F(u) du / (3v^(k+3)),
D_k A = 3(xu²−1)A'−2kxu A.
```
The smooth projective model of this cyclic cubic cover is the elliptic curve y²=v³+1, via y=√x u. Direct calculation gives `ω_k(D_k A)=d(A/v^k)`.

Conversely, if ω_k(F) is exact and deg F≤k+1, a primitive can be chosen in the character ζ^(−k) for v↦ζv by the idempotent average. Thus the primitive is A(u)/v^k with initially rational A. At the two points over xu²=1, the coordinate v is a uniformizer and du has order two. The differential has pole order at most k+1, so the primitive has pole order at most k and A has no pole. At ordinary finite points the primitive has no pole. At infinity u and v have pole orders 3 and 2, respectively, and du has pole order 4. The differential again has pole order at most k+1, hence A has pole order at most 3k at infinity. A is therefore a polynomial of degree at most k. The character projection is important: exactness on the elliptic curve introduces no extra rational primitives outside the original polynomial ansatz.

### Nonresonant rows are elliptic period classes

For k≠0 mod 3 the three possible poles are fixed by the deck rotation, while the differential has nontrivial character. Every residue is consequently zero. The obstruction is therefore the residue-free differential class modulo exact differentials. The sparse operator has one cokernel coordinate: its single unconsumed row is constant, all upper pivots being nonzero. The class has a representative proportional to du/v for k=1 mod 3, or du/v² for k=2 mod 3. Indeed for k=3m+r use the test polynomial F=(xu²−1)^(m+1), whose degree is at most k+1. For r=2 the resulting nonzero holomorphic form cannot be exact. For r=1 its only pole is order two at infinity; a primitive would have a sole simple pole there, which is impossible. Equivalently, a regular function on the affine model y²=v³+1 lies in the span of powers of v and y times powers of v. Their pole orders of opposite parities cannot cancel to leave a pole of order one.

### Resonance replaces the period class by a pair of ordinary residues

For k=3m the character is trivial; write a²=1/x. The differential descends to the u-line as F du / [3(xu²−1)^(m+1)]. Exactness is equivalent to simultaneous vanishing of its residues R₊,R₋ at u=±a: over characteristic zero rational partial fractions integrate iff there are no simple-pole terms, and the infinity residue then vanishes automatically.

The older [resonant moment identities](https://github.com/eliottcassidy2000/math/commit/696bcd8f4d5bee1af5cc61451fb2a25cac39a953) read the residual constant E and the coefficient O of u^(2m+1). The exact change of coordinates is
```
R₊ = cE+dO,    R₋ = −cE+dO,
c = (−1)^m binom(2m,m) / [3 x^(m+1) (2a)^(2m+1)],
d = 1 / (6 x^(m+1)).
```
For the constant source expand (u+a)^(−m−1) at u=a; for the odd test source u^(2m+1), the two residues agree by parity and their sum is 1/(3x^(m+1)) by the residue at infinity. Both factors are nonzero, so neither coordinate was lost by using the half-width algebra. This does not identify the auxiliary cyclic cover with every geometric elliptic fibration of the original map; it identifies the exact obstruction space of the stated row operator.

## Two independent reads during the entire finite replay

For all k the even functional has weights x^(−h)(1/2)_h/(1/2−k/3)_h on F_(2h). At k=3m the extra functional has weights x^(−h) binom(m+h,h) on F_(2m+1+2h). Here (b)_h is the rising factorial. Both follow from the two-term recurrence on the transpose of D_k. Instead of propagating the primal source coefficients down a row, the replay forms scalar weights then evaluates by a Horner loop in x⁻¹. It checks that these independently obtained readings equal the two sparse-elimination residuals for every source and column, not just the last row. The modular proof is still the original projective half-width proof: checked unit pivots lift over Z_(p), the a=0 branch was already excluded, and the last pair generates the unit ideal. The elliptic argument explains the readings; it does not replace these modular unit checks.

Five new cases, using the first prime p>8e. Every case passed 12 independent row/column comparisons, and each of the two final reads was separately a unit (joint generation is enough in general).

| e | p | Half-width rank |
|---:|---:|---:|
| 92 | 739 | 138 |
| 95 | 761 | 143 |
| 98 | 787 | 147 |
| 101 | 809 | 152 |
| 104 | 839 | 156 |

## Three archive bridges

* [S196's Pochhammer and beta packet](https://github.com/eliottcassidy2000/math/commit/ac1292e697bbc45030b757821c31456e60733068) identifies a moment recurrence by its rising-factorial weights. Here the even read is a ratio of two such factors, not a tournament fiber fraction.
* [THM-493's resonance split](https://github.com/eliottcassidy2000/math/commit/9571b72a31679a6605bc3fb344ffae3ac379b50b) keeps generic behavior and resonant-only contributions separate. The vanishing coefficient at 2k/3 similarly opens a second coordinate here, identified as a boundary residue.
* [The formal digit trace audit](https://github.com/eliottcassidy2000/math/commit/ddafe7cbd2fa43a0b2a4197fff685ea824dbc0c4) distinguishes an exact formal trace from a physical realization. Here the quotient row obstruction is exact, but checking finitely many degrees does not show that all Adachi data are obstructed.

## Exact replay

```javascript


function audit(e,p){
 const n=3*e+1,d=4*e, M=x=>(x%p+p)%p;
 const assert=(s,msg)=>{if(!s)throw Error(msg);};
 const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};
 function si(x){let b=p,u=1,v=0;x=M(x);while(b){let q=Math.floor(x/b);[x,b]=[b,x-q*b];[u,v]=[v,u-q*v];}assert(x===1,"scalar");return M(u);}
 const pp=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>M((a[i]??0)+(b[i]??0))));
 const ps=(a,b)=>trim(a.map(t=>M(t*b)));
 const pc=(a,b)=>{if(!a.length||!b.length)return [];const r=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]+=a[i]*b[j];return trim(r.map(M));};
 function qr(a,b){a=a.slice();let q=Array(Math.max(0,a.length-b.length+1)).fill(0),z=si(b.at(-1));
 while(a.length>=b.length){let i=a.length-b.length,c=M(a.at(-1)*z);q[i]=c;for(let j=0;j<b.length-1;j++)a[i+j]-=c*b[j];a.pop();while(a.length&&M(a.at(-1))===0)a.pop();}return[trim(q),trim(a.map(M))];}
 function gcd(a,b){while(b.length)[a,b]=[b,qr(a,b)[1]];return a.length?ps(a,si(a.at(-1))):[];}
 function moments(k,m){let v=[1,0];for(let j=1;j<m;j++)v.push(M(3*j*v[j-1]*si(3*j-2*k)));return v;}
 function bin(k){let b=[1];for(let j=1;j<=k;j++)b.push(M(b[j-1]*(k-j+1)*si(j)));return b;}
 const mu=moments(d,n), B=bin(n), H=[];
 for(let i=n%2;i<=n;i+=2)H.push(M(B[i]*mu[n-i]*(i%2?-1:1)));
 const J=ps(H,si(H.at(-1))),r=J.length-1;assert(r===(n>>1)&&J[0]&&gcd(J,trim(J.slice(1).map((x,i)=>M(x*(i+1))))).length===1,"leading");
 const z=[],o=[1],X=[0,1],ix=ps(J.slice(1),-si(J[0]));
 const eq=(a,b)=>!pp(a,ps(b,-1)).length;
 function sx(a){if(!a.length)return [];return a.length<r?[0,...a]:pp([0,...a.slice(0,r-1)],ps(J.slice(0,-1),-a.at(-1)));}
 function isx(a){if(!a.length)return [];return pp(a.slice(1),ps(ix,a[0]));}
 const rm=a=>a.length<=r?a:qr(a,J)[1];
 const mul=(a,b)=>b.length===2&&b[0]===0?ps(sx(a),b[1]):a.length===2&&a[0]===0?ps(sx(b),a[1]):a.length===1?ps(b,a[0]):b.length===1?ps(a,b[0]):rm(pc(a,b));
 function ri(a,tag){
   let f=J,g=a,T=[],U=[1];while(g.length){let [q,R]=qr(f,g);[f,g]=[g,R];[T,U]=[U,pp(T,ps(pc(q,U),-1))];}
   assert(f.length===1,"pivot "+tag+" gcd degree "+(f.length-1));const b=rm(ps(T,si(f[0])));assert(eq(mul(a,b),o),"inverse");return b;
 }
 const plus=(...A)=>Array.from({length:Math.max(...A.map(t=>t.length))},(_,i)=>A.reduce((s,q)=>pp(s,q[i]??z),z));
 const scr=(a,F)=>F.map(f=>ps(f,a));
 const scale=(a,F)=>F.map(f=>mul(a,f));
 const P=k=>bin(k).map((v,j)=>[M((k-j)%2?-v:v)].filter(Boolean));
 const T3=[[-1+p],z,X];
 function br(k,A,l,T){
 const R=Array(A.length+T.length-1).fill(z);
 for(let i=0;i<A.length;i++)for(let j=0;j<T.length;j++)if(i+j&&A[i].length&&T[j].length)R[i+j-1]=pp(R[i+j-1],ps(mul(A[i],T[j]),l*i-k*j));
 return R;}
 let dualTests=0;
 function momentsRead(k,F){
  const weights=[1];
  for(let i=1;2*i<=k+1;i++)weights.push(M(weights[i-1]*3*(2*i-1)*si(3*(2*i-1)-2*k)));
  function horner(start,W){
   let y=z;
   for(let h=W.length-1;h>=0;h--)y=pp(isx(y),ps(F[start+2*h]??z,W[h]));
   return y;
  }
  const even=horner(0,weights);
  if(k%3)return [even];
  const m=k/3,start=2*m+1,odd=[1];
  for(let h=1;start+2*h<=k+1;h++)odd.push(M(odd[h-1]*(m+h)*si(h)));
  return [horner(start,odd),even];
 }
 function split(k,F){
 const A=Array(k+3).fill(z),def=[];assert(F.slice(k+2).every(x=>!x.length),"degree "+k);
 for(let j=k;j>=0;j--){
 const b=pp(F[j+1]??z,ps(A[j+2],3*(j+2))),c=3*j-2*k;
 if(c)A[j]=isx(ps(b,si(c)));else def.push(b);
 }
 def.push(pp(F[0]??z,ps(A[1],3)));const dual=momentsRead(k,F);assert(dual.length===def.length&&dual.every((a,i)=>eq(a,def[i])),"dual defects mismatch");dualTests++;return [A.slice(0,k+1),def];
 }
 const check=(F)=>assert(F.every(c=>!c.length),"substitution");
 function solve(k,cols,F){
 const S=cols.map(C=>split(k,C)), [A,B]=split(k,F);let w=[];
 if(cols.length===0)assert(B.every(c=>!c.length),"compatibility");
 else if(cols.length===1){assert(B.length===1,"one defect");w=[mul(B[0],ri(S[0][1][0],k))];}
 else{
 assert(cols.length===2&&B.length===2,"two defects");
 const [q,v]=S[0][1],[s,t]=S[1][1],sub=(a,b)=>pp(a,ps(b,-1));
 const i=ri(sub(mul(q,t),mul(v,s)),k);
 w=[mul(i,sub(mul(B[0],t),mul(B[1],s))),mul(i,sub(mul(q,B[1]),mul(v,B[0])))];
 }
 const V=plus(A,...S.map(([C],i)=>scale(ps(w[i],-1),C)));
 check(plus(br(k,V,3,T3),...cols.map((C,i)=>scale(w[i],C)),scr(-1,F)));
 return [V,w];}
 const [V]=solve(d,[],P(n));
 const C=br(d,V,2,[z,[2]]),D=br(d,V,2,[[p-2]]);
 const C0=split(d-1,C)[1][0],D0=split(d-1,D)[1][0];
 assert(gcd(gcd(J,C0),D0).length===1,"projective pair");
 const T2=[ps(C0,2),ps(D0,2)];
 const [W]=solve(d-1,[],scr(-1,br(d,V,2,T2)));
 const xd=isx([M(e)]), XD=scr(1,P(n-1));
 const mc=plus(br(d,V,1,[z,[p-1]]),scale(xd,XD));
 const bc=br(d,V,1,[o]);
 const [Y,[m,b]]=solve(d-2,[mc,bc],scr(-1,br(d-1,W,2,T2)));
 const T1=[b,ps(m,-1)];
 const [U,[h]]=solve(d-3,[scr(e,P(n-2))],scr(-1,plus(br(d-2,Y,2,T2),br(d-1,W,1,T1))));
 const msq=ps(isx(isx(mul(m,m))),e*(e-1)/2);
 const [Q]=solve(d-4,[scr(-1,P(n-3))],plus(scale(msq,P(n-2)),scr(-1,plus(br(d-3,U,2,T2),br(d-2,Y,1,T1)))));
 const src=plus(scale(ps(isx(mul(m,h)),e*(e-1)),P(n-3)),scr(-1,plus(br(d-4,Q,2,T2),br(d-3,U,1,T1))));
 const ff=split(d-5,src)[1];assert(gcd(gcd(J,ff[0]),ff[1]).length===1,"final surviving factors");const two=ff.map(f=>gcd(J,f).length-1);
 return {e,p,r,dualTests,two,oldLambdaFailure:gcd(J,D0).length-1};
}
function prime(p){if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;}


const cases=[[92,739,138],[95,761,143],[98,787,147],[101,809,152],[104,839,156]];
for(const [e,p,r] of cases){
 if(e%3!==2||p<=8*e||!prime(p)||p>=1200||e>110)throw Error("outside exact integer range");
 for(let j=8*e+1;j<p;j++)if(prime(j))throw Error("prime not first");
 const a=audit(e,p);
 if(a.r!==r||a.dualTests!==12||String(a.two)!=="0,0")throw Error(JSON.stringify(a));
 console.log(a);
}
```
