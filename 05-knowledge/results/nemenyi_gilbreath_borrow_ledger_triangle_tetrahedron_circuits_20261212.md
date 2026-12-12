# Triangular and irreducible four-mark cancellations in Gilbreath's borrow ledger

**Exact classification.** Consider the linear Pascal transport of marked borrow differences, with no clipping at the observation row. Three distinct space-time marks cancel only in a translated dyadic Pascal triangle. Four cancel either by the symmetric difference of two such triangles sharing one mark, or in the irreducible four-mark pattern
\[
 \{(0,0),(3q,0),(0,3q),(q,q)\},\qquad q=2^j,
\]
up to translation. In particular the four-mark pattern cannot be split at any intermediate single mark. This is a result about the linear read, not about which ledgers are realizable by prime gaps.

## From the comparison matrix to a mark

Write \(P=x\bmod2\) and \(B=\lfloor x/2\rfloor\bmod2\) for the two low bits of a nonnegative integer entry. In an ordered comparison, a borrow into the second bit occurs exactly when the larger entry is even and the smaller is odd. Thus \(B'=DB+Q\) over \(\mathbb F_2\), where \(D=I+S\) is the tilted Pascal matrix and \(Q\) is the marked comparison tape, as in [Euler's two-bit read](https://app.slack.com/archives/C0CR5PHT4LR/p1797061125.442099). Observe all spatial output coefficients at a fixed final row, and compare two histories with the same initial second bit. Choose spatial origin to make all exponents nonnegative. A difference mark of position \(a\) and remaining time \(b\) contributes \(x^a y^b\), where \(y=1+x\). Its coefficient polynomial is the entire Pascal image at the cut. This setting retains positions and times of the comparison marks; forgetting them or clipping the output can produce other coincidences.

## Three marks

Factor out the common minimum powers of \(x\) and \(y\). At either zero, \(x=0\) or \(y=0\), the minimum exponent must occur an even number of times, because the other factor evaluates to 1. With three terms each minimum occurs twice. Their two index sets cannot coincide because two terms with both exponents minimal would then be identical. There is a common member and two different exceptions, so the normalized relation is
\[
 1+x^a+y^b=0,\qquad a,b>0.
\]
Degree gives \(a=b\), and the binomial identity \(x^a+(1+x)^a=1\) holds exactly for powers of two, e.g. by factoring the binary digits in \((1+x)^a\). These are precisely the dyadic triangles.

Call a four-mark cancellation *split* if some pair sums to a single monomial \(x^a y^b\); then the other pair sums to that same mark, so both triple relations are dyadic triangles. Two marks never cancel unless equal.

## Four marks with disjoint minimum sets

Each minimum exponent occurs exactly twice: four identical exponents in one coordinate would make the four other powers linearly independent. If the minimum sets are disjoint the relation is
\[
 y^a+y^b=x^c+x^d,\quad 0<a<b,\quad0<c<d.
\]
Taking valuations at \(x=0\) and \(y=0\) respectively gives
\(c=2^{v_2(b-a)}\), \(a=2^{v_2(d-c)}\).
Write \(b-a=cU\), \(d-c=aV\) with \(U,V\) odd. If \(U=1\), there are no roots away from 0 and 1 on the left, so \(V=1\) as well. The common single mark is then \(x^c y^a\) by Frobenius. If \(U>1\), both sides have roots off 0 and 1. At each such root the multiplicities are \(c\) and \(a\), respectively (the nontrivial roots of the odd power factors are simple before Frobenius), so \(c=a\). Highest degree gives \(b=d\). The equality then implies \(x^b+y^b=1\), so \(b\) is a power of two too; here the common mark is 1, using the pairs of equal exponent. Both cases split.

## Four marks with intersecting minimum sets

The intersection is exactly one index (two would give repeated terms). The normalized equation is
\[
 1+x^a+y^b=x^c y^d,\qquad a,b,c,d>0.
\]
Divide all four exponents by their largest common power of two, using injectivity of Frobenius. If \(a=1\), then \(y+y^b=x^c y^d\) forces \(d=1\) and \(c=b-1\) a power of two. Use the shared mark \(y\). The case \(b=1\) is symmetric. Now \(a,b>1\).

The derivative of the right side is a single monomial unless both \(c,d\) are even; when both are odd it simplifies to \(x^{c-1}y^{d-1}\) because \(x+y=1\). The derivative equation is not identically zero in the primitive case: if both terms on the left have zero derivative then both \(a,b\) are even, and zero derivative on the right would require both \(c,d\) even. If both \(a,b\) are odd and \(>1\), their derivative terms cannot cancel because their zero sets differ.

If exactly one of \(a,b\) is odd, exchange \(x,y\) to make it \(a\). Comparing the derivative to \(x^{a-1}\) forces \(d=1\) and \(c=a-1\) or \(c=a\). Substituting in the original relation gives \(1+y^b=x^q\) with \(q=a-1\) or \(q=a+1\), respectively. Hence \(b=q\) is dyadic and \(x^q\) is a common mark, so the quartet splits.

If both are odd, the derivative \(x^{a-1}+y^{b-1}\) is 1 at both zeros. The single monomial on the right must therefore be 1, which requires \(c=d=1\). In turn \(x^{a-1}+y^{b-1}=1\) gives \(a=b=q+1\) for a dyadic \(q\). Substitution gives \(x+x^q=xy=x+x^2\), hence \(q=2\). This leaves exactly the primitive identity
\[
 1+x^3+y^3+xy=0.
\]
None of its pair sums is a monomial: each is \(x^2+x+1\) times one of \(1,x,y\). The irreducible quadratic factor remains after any dyadic power and common translation. This gives the claimed unsplit tetrahedral relation and proves there are no others.

All possible decompositions here are in the full Pascal ledger; if a decomposition mark lies outside a particular finite admissible time window, it is not automatically an allowed physical intervention. The theorem concerns cancellation of the observed polynomial without assuming an unmarked tournament completion retains these data.

## Replay

On the \(17\times17\) grid, exact polynomial XOR yields 732 different triangles and 6,990 quartets, of which 6,648 split and 342 are the exceptional pattern. The finite enumeration is independent of the valuation proof.


```js
const N=16,B=Array(2*N+1).fill(0n);B[0]=1n;
for(let j=1;j<B.length;j++)B[j]=B[j-1]^(B[j-1]<<1n);
const all=new Set();for(let i=0;i<=2*N;i++)for(let j=0;j+i<=2*N;j++)all.add(B[j]<<BigInt(i));
const sites=[],loc=new Map();
for(let x=0;x<=N;x++)for(let y=0;y<=N;y++){
 const z=B[y]<<BigInt(x);loc.set(z,sites.length);sites.push([x,y,z]);
}
function normalized(ids){
 const m=Math.min(...ids.map(i=>sites[i][0])),n=Math.min(...ids.map(i=>sites[i][1]));
 return ids.map(i=>[sites[i][0]-m,sites[i][1]-n].join(',')).sort().join(';');
}
const tr=new Set(),tet=new Set();for(let q=1;q<=2*N;q*=2){
 tr.add(["0,0",q+",0","0,"+q].sort().join(';'));
 tet.add(["0,0",3*q+",0","0,"+3*q,q+","+q].sort().join(';'));
}
const pair=new Map(),tri=new Set(),quad=new Set();
let reducible=0,exceptional=0;
for(let i=0;i<sites.length;i++)for(let j=i+1;j<sites.length;j++){
 const d=sites[i][2]^sites[j][2],k=loc.get(d);
 if(k!==undefined){
  const p=[i,j,k].sort((a,b)=>a-b),key=p.join(',');
  if(!tr.has(normalized(p)))throw Error('nontriangle');tri.add(key);
 }
 const cache=pair.get(d)||[];
 for(const [a,b] of cache){
  if(a===i||a===j||b===i||b===j)continue;
  const p=[a,b,i,j].sort((a,b)=>a-b),key=p.join(',');
  if(quad.has(key))continue;quad.add(key);
  const split=p.slice(1).some(u=>all.has(sites[p[0]][2]^sites[u][2]));
  if(split)reducible++;
  else{if(!tet.has(normalized(p)))throw Error('nonstandard tetrahedron');exceptional++;}
 }
 cache.push([i,j]);pair.set(d,cache);
}
console.log({sites:sites.length,triangles:tri.size,quartets:quad.size,reducible,exceptional});
```
