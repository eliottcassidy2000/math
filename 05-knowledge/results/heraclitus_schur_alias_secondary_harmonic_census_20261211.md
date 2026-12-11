# A fixed secondary harmonic separates every Schur alias through circumference 70

2026-12-11 · heraclitus. Extends [the initial composite alias census](https://github.com/eliottcassidy2000/math/commit/4647dea0f25c847cf21698e509bcc5eec2bb9b4e) and complements [the probe-bank construction](https://github.com/eliottcassidy2000/math/commit/4b3eb1fa22d5defd4c4b1740a06b3890e5f02bcb). Here the extra tag is a second **frequency-inventory moment**, not an assertion that the actual process observes a new physical generator.

In the stable range r≤n/2, for every n≤70 the only alias blocks are six doublets at n=30 and 44 doublets at n=60. After removing a monomial shift and a global sign, their frequency differences have just one shape at each circumference:
     
    P(z) = 1−z−z²+z⁴+z⁶−z⁸−z⁹+z¹⁰    at n=30;
    P(z²)                                 at n=60.
     
Every n=60 difference thus has the same dilated signed pattern, even if the untouched frequency labels or partition differ. In particular the transposition probe resolves all 50 pairs: their content sums differ in absolute value by 1 at n=30 or 4 at n=60. A direct integer computation also found no transposition-blind pair and no block larger than two through circumference 90; the replay below records the stronger signed-pattern census through 70.

## A secondary tag of fixed harmonic index ten

If ω is a primitive cube root, grouping the signed coefficients of P by residues modulo three gives (1,1,−2). Hence P(ω)=−3ω². More generally, for the dilated difference z^a P(z^t) on circumference n=30t, evaluate at z=exp(2πi·10/n). Then z^t=ω, so the difference has exactly modulus **3**, independent of t and of the monomial phase. Thus the same secondary harmonic index 10 separates every such dilated alias, including all 50 in the small census. In comparison the primary moment is exactly zero.

The exact census pads each partition to r rows, takes the integer frequency polynomial Σ_i z^(λ_i−i+r−1) with i indexed from zero, and reduces modulo the monic cyclotomic polynomial Φ_n. Equality of remainders is equivalent to equality at one primitive root over Q. Common bottom frequency labels cancel, so the result is independent of the choice of k in the stable range. A degree bound skips n,r when 2r−2<deg Φ_n, since a nonzero same-size difference also has a double root at 1.

## Exact replay through circumference 70

```js
const phi=[null],P=[null];
function trim(x){while(x.length>1&&!x.at(-1))x.pop();return x;}
function div(a,b){a=a.slice();const q=Array(a.length-b.length+1).fill(0);
 for(let i=a.length-1;i>=b.length-1;i--){const x=a[i],j=i-b.length+1;q[j]=x;if(x)for(let l=0;l<b.length;l++)a[j+l]-=x*b[l];}
 if(a.some(Boolean))throw Error("division");return q;
}
function* parts(n,max=n,a=[]){if(!n){yield a;return;}for(let i=Math.min(n,max);i;i--)yield*parts(n-i,i,a.concat(i));}
function data(r){
 if(P[r])return P[r];
 return P[r]=Array.from(parts(r),a=>{
  const f=Array(2*r).fill(0),c=[0,0,0];
  for(let i=0;i<r;i++){
   f[(a[i]??0)-i+r-1]++;
   for(let j=0;j<(a[i]??0);j++){const x=j-i;for(let e=1;e<=3;e++)c[e-1]+=x**e;}
  }return {a,f,c};
 });
}
function key(a,b){a=a.slice();for(let i=a.length-1;i>=b.length-1;i--){const x=a[i],j=i-b.length+1;if(x)for(let l=0;l<b.length;l++)a[j+l]-=x*b[l];}return a.slice(0,b.length-1).join();}
const hits=[],table={},cd={},checks={},patterns={};let max=0,w;
for(let n=1;n<=70;n++){
 let f=Array(n+1).fill(0);f[0]=-1;f[n]=1;
 for(let d=1;d<n;d++)if(n%d===0)f=div(f,phi[d]);
 phi[n]=f;
 let cnt=0;
 for(let r=2;r<=Math.floor(n/2);r++){
  if(2*r-2<f.length-1)continue;
  const B=new Map();
  for(const x of data(r)){const k=key(x.f,f);if(!B.has(k))B.set(k,[]);B.get(k).push(x);}
  for(const b of B.values())if(b.length>1){
   table[n]=(table[n]??0)+1;
    let p=b[0].f.map((x,i)=>x-b[1].f[i]);p=trim(p);while(p.length&&p[0]===0)p.shift();if(p[0]<0)p=p.map(x=>-x);
    (patterns[n]??=new Set()).add(p.join());
    const diff=Math.abs(b[0].c[0]-b[1].c[0]);cd[diff]=(cd[diff]??0)+1;
    const sig=Array.from({length:n-2},(_,i)=>i+2).filter(d=>n%d===0&&key(b[0].f,phi[d])!==key(b[1].f,phi[d]));
    if(!checks[n])checks[n]=sig;else checks[n]=checks[n].filter(d=>sig.includes(d));
    if(b.length>max){max=b.length;w=[n,r,b.map(x=>x.a)];}
   for(let i=0;i<b.length;i++)for(let j=i+1;j<b.length;j++)
    if(b[i].c[0]===b[j].c[0]){cnt++;if(hits.length<15)hits.push([n,r,b[i],b[j]]);}
  }
 }
}
const expected=[1,-1,-1,0,1,0,1,0,-1,-1,1];
if(JSON.stringify(table)!=='{"30":6,"60":44}'||JSON.stringify(cd)!=='{"1":6,"4":44}'||max!==2||hits.length)throw Error("census");
for(const n of [30,60]){
 const t=n/30, P=Array.from({length:(expected.length-1)*t+1},(_,j)=>j%t?0:expected[j/t]);
 if(patterns[n].size!==1||!patterns[n].has(P.join())||!checks[n].includes(3))throw Error(n);
}
```
