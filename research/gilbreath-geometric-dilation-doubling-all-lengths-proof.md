# Doubling uniquely optimizes the geometric dilation bank at every length

In the [normalized four-hole model](https://github.com/eliottcassidy2000/math/blob/abac3e03a7bb523a42e720522010f5a015d02d6f/research/ramanujan-gilbreath-three-dilations-six-shutdowns.md), let the \(k\) distinct dilations be \(1,\lambda,\ldots,\lambda^{k-1}\). For either prime class 3 or 7 and every \(k\ge3\), the largest number of closed base shifts is **\(4k-6\)**, and the unique optimal ratio up to reversal is **2**. This holds over the rational-stock chart even when \(\lambda\) is complex, and for each fixed \(k\) in sufficiently large finite characteristic. It does not bound unrestricted banks of \(k\) dilations or represent physical common starts.

## Why a finite chart solves all lengths

Write \(F(a)\) for the forbidden-hole mask at stock address \(a\); it is empty outside the finite stock. No single mask is full. Thus if rational \(\lambda\) closes a shift, some nonzero power of \(\lambda\) is a ratio of two distinct stock addresses. The replay verifies that every reduced numerator and denominator of such ratios has absolute value at most **245**. If \(\lambda\ne\pm1\), an exponent of a stock-ratio power therefore has magnitude at most seven: one of the reduced numerator or denominator of \(\lambda\) is at least two in magnitude. Listing exact rational roots and identifying reversal leaves 399 candidate ratios in class 3 and 406 in class 7. Only 27 and 34, respectively, have productive orbits.

On each orbit under multiplication by \(\lambda\), list the stock's exponent positions and masks. A full-mask span \([a,b]\) contributes the interval of initial exponents \([b-k+1,a]\), if nonempty. The exact score is the size of the union of those intervals, summed over orbits. For 2 there are four productive orbits, each with one minimal span: two have length two and two have length three. Their scores sum to \(2(k-1)+2(k-2)\).

Every stock orbit has exponent diameter at most seven. At \(k\ge8\), the intervals of starts in a productive orbit have a common point (its lowest stock exponent), so its total is affine of slope one. The replay checks that every competing ratio has at most four productive orbits and scores strictly below doubling for \(3\le k\le8\), which settles every larger length as well. The rational pair bound is two; the separate ratio \(-1\) is covered by the [full pair census](https://github.com/eliottcassidy2000/math/blob/7b9e447d820c4634632ded241a278fc1caa55d4d/research/gilbreath-two-phase-arbitrary-dilation-shutdown-sharp-stabilization.md).

## Irrational ratios cannot improve the score

If \(\lambda\) has no nonzero rational power, no two hits can occur at a common base shift. Otherwise let \(h\) be the least positive exponent with \(\lambda^h\) rational. Hits at one base shift all have exponents in a single residue class modulo \(h\), so different classes contribute disjoint scores. After rescaling, each class is a rational progression. A singleton closes nothing; a class of length \(\ell\ge2\) contributes at most \(4\ell-6\), including the two-term case. If \(\lambda^h=\pm1\), distinctness limits each class to at most two terms and this bound still applies. For nonrational \(\lambda\), at least two classes are nonempty because \(h\ge2\); their total is strictly less than \(4k-6\).

## Finite-characteristic transfer

For fixed \(k\), every collision of labeled candidate shifts \(a\lambda^{-i}\) is a test \(\lambda^j=s\), with \(1\le j<k\) and \(s\) a stock ratio or 1. A finite pattern of these tests determines the score and distinctness of powers. Include \(\lambda=2,1/2\) among the tests to preserve uniqueness. A pattern unsatisfiable over \(\mathbb C\) is unsatisfiable outside finitely many primes: the gcd of its required equality polynomials is squarefree (unless the equality list is empty, when the pattern has a generic solution). If none of its complex roots obey all inequalities, that gcd divides the product of the excluded polynomials. Reduce the rational Bézout identity and divisibility outside the finitely many denominator primes to rule out the same pattern over the residue field. The score at 2 also stabilizes by reduction of its finitely many comparisons. This requires fixed \(k\), not a cutoff uniform in \(k\).

Archive lenses: [rooted size change](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/rooted-size-change) transfers finite span information to an unbounded parameter; [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision) distinguishes collision from reduction; [period versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/period-vs-cokernel) motivates retaining the orbit relation before counting windows.

```js
const H=[[0,0,2,9,17,17],[0,2,2,9,17,17]],R=[[51,65,75,87,95],[51,65,75,87,87]],D={1:[6,2],3:[8,4],5:[2,6],7:[4,8]};
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function key(n,d){const g=gcd(n,d)*Math.sign(d);return [n/g,d/g].join("/");}
function build(ds){
 const d=Math.min(...ds),holes=Array.from({length:d},(_,i)=>6-d+i),tab=new Map();
 const E=H.flatMap((h,i)=>[...h.map((b,j)=>[j,b]),...R[i].map((b,j)=>[6-ds[i]+j,b])]);
 for(const t of holes)for(const [j,b] of E)if(j!==t){
  const a=key(35-b,j-t);if(!tab.has(a))tab.set(a,new Set());tab.get(a).add(t);
 }
 return {holes,tab};
}
function profile(orbits,K){
 let c=0;for(const [o,E,spans] of orbits){
   const ints=spans.map(([a,b])=>[b-K+1,a]).filter(([l,r])=>l<=r).sort((x,y)=>x[0]-y[0]);
   let last=-Infinity;
   for(const [l,r] of ints)if(r>last){c+=r-Math.max(l,last+1)+1;last=r;}
 }
 return c;
}const G=(a,b)=>b?G(b,a%b):a<0n?-a:a;
function rat(n,d){let g=G(n,d)*(d<0n?-1n:1n);return [n/g,d/g];}
const str=R=>R.join("/"),parse=s=>s.split("/").map(BigInt);
const mul=(A,B)=>rat(A[0]*B[0],A[1]*B[1]), div=(A,B)=>rat(A[0]*B[1],A[1]*B[0]);
function roots(n,d){
 const roots=[];for(let k=1;k<=16;k++){
  if(n<0n&&k%2===0)continue;
  const m=n<0n?-n:n;
  const root=x=>{let a=1n,b=x;while(a<b){const c=(a+b+1n)/2n;if(c**BigInt(k)<=x)a=c;else b=c-1n;}return Number(a);};const A=root(m),B=root(d);
  if(BigInt(A)**BigInt(k)!==m||BigInt(B)**BigInt(k)!==d)continue;
  roots.push([n<0n?-BigInt(A):BigInt(A),BigInt(B)]);
  if(k%2===0)roots.push([-BigInt(A),BigInt(B)]);
 }return roots;
}
function productive(A,base){
 const P=new Map([["1/1",0]]);let x=[1n,1n];for(let e=1;e<=16;e++){
  x=mul(x,base);P.set(str(x),e);P.set(str(div([1n,1n],x)),-e);
 }
 const done=new Set(),out=[];
 for(const [a] of A)if(!done.has(str(a))){
  const m=new Map;
  for(const [b,B] of A){
   const e=P.get(str(div(b,a)));if(e!==undefined){done.add(str(b));m.set(e,B);}
  }
  const E=[...m.keys()].sort((a,b)=>a-b);
  if(new Set([...m.values()].flatMap(s=>[...s])).size<4)continue;
  const spans=[];
  for(let i=0;i<E.length;i++){
   const S=new Set;for(let j=i;j<E.length;j++){
    for(const b of m.get(E[j]))S.add(b);
    if(S.size===4){spans.push([E[i],E[j]]);break;}
   }
  }
  out.push([str(a),E,spans.filter(([a,b],i)=>i+1===spans.length||spans[i+1][1]>b)]);
 }
 return out;
}
function full(c){
 const A=[...build(D[c]).tab].map(([a,B])=>[parse(a),B]);
 const bases=new Set();let max=0n;
 for(const [a] of A)for(const [b] of A){const [n,d]=div(a,b);
  if(n===d||n===-d)continue;
  if(n>max)max=n;if(-n>max)max=-n;if(d>max)max=d;
  for(const f of roots(n,d))if((f[0]<0n?-f[0]:f[0])>f[1])bases.add(str(f));}
 const out=[];
 for(const s of bases){
   const P=productive(A,parse(s));if(P.length)out.push([s,P]);
 }
 return {max:String(max), tested:bases.size,out};
}
for(const c of [3,7]){
 const f=full(c);if(f.max!=="245"||f.tested!==(c===3?399:406)||f.out.length!==(c===3?27:34))throw Error("stock census");
 for(const [s,O] of f.out){
  for(const [,E] of O)if(E.at(-1)-E[0]>7)throw Error("nonlinear tail");
  for(let k=3;k<=8;k++){
   const v=profile(O,k),target=4*k-6;
   if(s==="2/1"?v!==target:v>=target)throw Error("sharp geometric budget");
  }
  if(O.length>4)throw Error("eventual comparison slope");
  if(profile(O,2)>2)throw Error("pair budget");
 }
}
```
