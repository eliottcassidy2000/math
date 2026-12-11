# The quinary hyperplane bank's exact erasure thresholds

[Erdős's ternary critical-normal theorem](https://github.com/eliottcassidy2000/math/commit/80545806e268a964f4a00aaafdc97d727bc6f2d3) distinguishes failure with and without a surviving spanning set. Apply the [normal highest-derivative test](https://github.com/eliottcassidy2000/math/commit/7666d1d924f90677b812be790587cf2387e00945) to the complete hyperplane bank on the three-dimensional five-state cube. Its 31 projective normals give the following sharp finite numbers.

| Input valuation index \(e\) | First erasures causing failure | First erasures causing a **spanning** failure |
|---:|---:|---:|
| 1 (full cyclotomic) | 10 | 10 |
| 2 (intermediate) | 15 | 15 |
| 4 (ordinary integers) | 25 | 26 |

In the intermediate case every first-failure survivor set is a union of **three concurrent projective lines**. In the ordinary case every first-failure survivor set is one projective line; every five-normal spanning bank fails, with exactly one invisible direction, but every six-normal spanning bank succeeds. These are worst-case erasures from the full bank, not the minimum size of a chosen good bank.

## A construction with \((e+1)p\) nonzero reads for every prime

For general \(p\) in dimension three, set \(s=p+e-2\) and \(k=e-1\). The highest derivative test sends a reduced degree-\(s\) form \(F\) to all \(\partial^\beta F\) with \(|\beta|=k\), evaluated at a normal. Start with a binary form in \(X,Y\), with exponents less than \(p\). Its order-\(k\) partials \(M_i=\partial_X^i\partial_Y^{k-i}F\) satisfy
\[
XM_{i+1}+YM_i=0,
\]
because they are the radial derivatives of forms of degree \(s-k+1=p\). Consequently \(M_i=(-Y)^i X^{k-i}G\), for a binary homogeneous form \(G\) of degree \(p-e\): repeatedly use that \(X,Y\) are coprime to move the required factors into \(M_0\) or \(M_k\). For \(k=0\) the statement means \(G=F\). The map \(F\mapsto G\) is injective because an order-\(k\) derivative detects each reduced monomial by choosing a derivative dominated by its exponent tuple; its coefficient is a unit and no other monomial yields the same derivative monomial for that tuple. Both spaces have dimension \(p-e+1\), hence the map is onto.

At a nonzero pair \((X,Y)\), the derivative tensor vanishes exactly when \(G(X,Y)=0\). At the vertex \(X=Y=0\) it always vanishes. Taking \(G\) with \(p-e\) distinct projective roots gives a critical set consisting of \(p-e\) concurrent projective lines (plus the vertex if there are no lines). The nonzero read support has exactly \((e+1)p\) normals. This proves a universal upper bound on the first erasure threshold in dimension three. It is not asserted sharp for arbitrary \(p,e\).

## The three matching lower bounds at \(p=5\)

For \(e=1\) the test is evaluation of a projective quartic. If the zero set contains no whole line, counting lines through a zero bounds its size by \(1+6(4-1)=19\). If it contains a line, put that line at infinity and divide it off. The residual affine polynomial has total degree at most three and at most 15 affine zeros by the elementary grid polynomial bound (see the [multiplicity-method paper of Dvir–Kopparty–Saraf–Sudan](https://arxiv.org/abs/0901.2529)). There are at most 21 zeros including infinity. Four concurrent lines attain 21 and span.

For \(e=4\) and a spanning set of critical normals choose three of them as the coordinate axes. The pure axis order-three reads remove exactly the monomials having an exponent four. The residual degree-seven form has six coefficients, the permutations of \((3,3,1)\) and \((3,2,2)\). Enumerate its 3,906 projective coefficient vectors. Their critical-set sizes are 3, 4, 5 with multiplicities 3,416, 112, 378. The 378 five-sets containing the axes are all distinct, so each such bank has exactly one invisible direction; projective basis change proves the spanning assertion. A nonspanning bank lies in a line and has at most six points. One complete line fails by the binary construction, giving the nonspanning threshold as well.

For \(e=2\) the test is a gradient of degree five modulo Frobenius fifth powers. Normalize three spanning critical normals to the axes. Their gradient tests leave precisely the 12 monomials of degree five with every exponent at most three. A bank with at least 16 critical normals has at least 13 critical nonaxis normals; among the six lines through the first axis, one must contain at least three of them. Enumerate the 48 such triples of nonaxis normals and compute the simultaneous residual gradient kernels. The kernel dimensions are six or seven, so enumerate the projective vectors of those kernels, not all projective vectors in dimension 12. This gives a maximum of 16 critical normals, and exactly 76 first-failure sets containing the axes, all unions of three concurrent lines. Nonspanning sets have at most six normals. Three concurrent lines attain 16 by the binary calculation. Every union of this form can be brought to the same marked conclusion by choosing its pencil vertex coordinates, and the proof by normalization covers all spanning failures.

The 76 configurations also have a direct location count. A pencil vertex at one of the axes has four choices of its third line after the other two axis lines are fixed, yielding 12. A vertex on a coordinate side but not at an axis similarly has four choices, giving 48. For the remaining 16 vertices the three axis lines are all distinct and already fixed. The readout is insensitive to a distinct role for the pencil vertex only when the projective axes are not marked; the count here intentionally keeps them fixed.

## Exact replay

```js
const intermediate=(() => {
const p=5, mod=x=>(x%p+p)%p, inv=[0,1,3,2,4],N=[];
for(let i=0;i<3;i++)for(let j=0;j<5**(2-i);j++){const v=Array(i).fill(0).concat(1);let x=j;while(v.length<3){v.push(x%5);x=Math.floor(x/5);}N.push(v);}
const X=[];for(let a=0;a<=3;a++)for(let b=0;b<=3;b++){let c=5-a-b;if(c>=0&&c<=3)X.push([a,b,c]);}
function pow(a,b){let x=1;for(let i=0;i<b;i++)x=x*a%5;return x;}
const R=N.map(v=>[0,1,2].map(i=>X.map(m=>m[i]===0?0:m.reduce((r,x,j)=>r*pow(v[j],x-Number(i===j))%5,m[i]))));
const group=new Map(), use=[];
for(let i=0;i<N.length;i++){const v=N[i];if(v.filter(Boolean).length===1)continue;use.push(i);
 const [x,y,z]=v,k=y?mod(z*inv[y]):5;group.set(k,[...(group.get(k)??[]),i]);}
const freq={},seen=new Set(),max=[];let best=0,tests=0,systems=0;
function intersect(indices){
 const A=indices.flatMap(i=>R[i]).map(v=>v.slice());let n=0;const pivot=[];
 for(let j=0;j<X.length;j++){
  const k=A.findIndex((w,k)=>k>=n&&w[j]);if(k<0)continue;
  [A[n],A[k]]=[A[k],A[n]];const h=inv[A[n][j]];A[n]=A[n].map(x=>x*h%5);
  for(let k=0;k<A.length;k++)if(k!==n&&A[k][j]){const h=A[k][j];A[k]=A[k].map((x,i)=>mod(x-h*A[n][i]));}
  pivot.push(j);n++;
 }
 const free=X.map((_,i)=>i).filter(i=>!pivot.includes(i));
 freq[free.length]=(freq[free.length]??0)+1;systems++;
 const G=free.map(j=>X.map((_,i)=>i===j?1:!pivot.includes(i)?0:mod(-A[pivot.indexOf(i)][j])));
 const T=use.filter(i=>!indices.includes(i)).map(i=>[i,R[i].map(r=>G.map(g=>mod(r.reduce((s,x,h)=>s+x*g[h],0))))]);
 for(let start=0;start<free.length;start++)for(let j=0;j<5**(free.length-start-1);j++){
  let x=j,v=Array(start).fill(0).concat(1);while(v.length<free.length){v.push(x%5);x=Math.floor(x/5);}
  let Z=[...indices],bad=0;
  for(const [i,t] of T){
   if(t.every(row=>row.reduce((s,x,k)=>s+x*v[k],0)%5===0))Z.push(i);
   else if(++bad>31-16)break;
  }
  tests++;
  const z=3+Z.length;
  if(z>=16){const f=X.map((_,i)=>mod(G.reduce((s,g,j)=>s+g[i]*v[j],0)));
   const u=inv[f.find(Boolean)];const key=f.map(x=>x*u%5).join("");if(seen.has(key))continue;seen.add(key);
   if(z>best){best=z;max.length=0;}if(z===best)max.push({key,Z});
  }
 }
}
for(const L of group.values())for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)for(let k=j+1;k<L.length;k++)intersect([L[i],L[j],L[k]]);
if(best!==16||max.length!==76)throw Error("quadratic-subfield count");
 const axes=N.map((v,i)=>v.filter(Boolean).length===1?i:-1).filter(x=>x>=0);
 function col(a,b,c){const [x,y,z]=N[a],[u,v,w]=N[b],[h,i,j]=N[c];return ((x*(v*j-w*i)-y*(u*j-w*h)+z*(u*i-v*h))%5)===0;}
 const sets=new Set();
 for(const {Z} of max){
  const Q=[...axes,...Z].sort((a,b)=>a-b);sets.add(Q.join(","));
  if(!Q.some(a=>Q.filter(b=>b!==a&&N.every((_,c)=>!col(a,b,c)||Q.includes(c))).length===15))throw Error("not three concurrent lines");
 }
 if(sets.size!==76)throw Error("duplicate extremal supports");
 return {systems,tests,best,count:max.length};
})();
const ordinary=(() => {
const p=5,mod=x=>(x%p+p)%p;
const N=[];for(let i=0;i<3;i++)for(let j=0;j<p**(2-i);j++){
 const v=Array(i).fill(0).concat(1);let x=j;while(v.length<3){v.push(x%p);x=Math.floor(x/p);}N.push(v);
}
const tri=(sum,cap)=>{const T=[];for(let a=0;a<=cap;a++)for(let b=0;b<=cap;b++){let c=sum-a-b;if(c>=0&&c<=cap)T.push([a,b,c]);}return T;};
const X=tri(7,3),Ts=tri(3,3),pow=(a,b)=>{let x=1;for(let i=0;i<b;i++)x=x*a%p;return x;};
const fac=(a,b)=>{let x=1;for(let i=0;i<b;i++)x=x*(a-i)%p;return x;};
const M=N.map(v=>Ts.map(t=>X.map(m=>m.reduce((a,x,i)=>a*(x<t[i]?0:fac(x,t[i])*pow(v[i],x-t[i]))%5,1))));
const vhist={},max=new Set();
for(let start=0;start<X.length;start++)for(let j=0;j<p**(X.length-start-1);j++){
 let x=j,q=Array(start).fill(0).concat(1);while(q.length<X.length){q.push(x%p);x=Math.floor(x/p);}
 const Z=N.filter((_,i)=>M[i].every(row=>row.reduce((s,a,j)=>s+a*q[j],0)%p===0));
 vhist[Z.length]=(vhist[Z.length]??0)+1;
 if(Z.length>5)throw Error('ordinary counterexample');if(Z.length===5)max.add(Z.map(v=>v.join()).join(';'));
}
if(max.size!==378||vhist[5]!==378)throw Error('extremal cardinality');return {vhist,maxCount:max.size};
})();
({intermediate,ordinary});
```

## Three archive connections

- [Fixed-core hyperplane audit](https://github.com/eliottcassidy2000/math/commit/d57e38ae4d42571e78690f9426842f135acf7842) motivates separating failures in a proper flat from spanning failures before normalizing coordinates.
- [Heawood guard banks](https://github.com/eliottcassidy2000/math/commit/fae576085beb3bab9765e610a1d743cf79f0ac0b) motivate tracking erasure resilience even when exact minimum-bank budgets have already been found.
- [The \(K_4\) hafnian initial face](https://github.com/eliottcassidy2000/math/commit/62d650d5e83b967f48da22cbdcf902584fe1b107) motivates keeping the tested derivative order separate from lower orders. The cancellation of the radial contraction, rather than a full-multiplicity vanishing test, is what gives the binary pencil construction.

The transition from exact five-state robustness to all \(p\) remains open here outside the cyclotomic endpoint. The binary upper construction gives a specific distance target to test.
