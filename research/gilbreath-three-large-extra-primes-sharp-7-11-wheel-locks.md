# Three large extra primes: sharp folds 36 and 42 on the 7# and 11# wheels

Start from the sieve primes through p=7 or p=11 and add three distinct larger primes. Retain the sieve primes themselves and all nonsieved integers above the initial prime prefix, in increasing order. The leading 1 survives forever. The exact first fold whose whole tail is in {0,2}, counting the gap row as fold zero, is **36** for p=7 (each added prime >180) and **42** for p=11 (each added prime >238). The depth is attained for every choice of the three added primes. This is a finite-sieve theorem, not a claim about the consecutive primes.

## Dependency windows and the three deletions

The [two-prime result](https://github.com/eliottcassidy2000/math/blob/9a07e8b2ee9f76ab56d6426919e86acfb6a9d2b5/research/gilbreath-two-large-extra-primes-exact-transfer-and-small-wheel-obstruction.md) supplies fold 24 or 40 for any two deletions on the corresponding doubly infinite gap row. A window at the asserted lock fold L uses L+1 gaps and L+2 surviving sites. To see rigorously that it suffices to inspect L+4 old gaps, start with L+5 consecutive old sites; their span is at most 180 or 238 and thus at most three of them can be lost. They contain the entire dependency window if the block starts at its first survivor. These spans are the exact maxima over the base phases. Thus each new prime can act at most once in such a window. A coincidence of deleted sites leaves at most two losses and is already covered.

Index the three deleted old sites as i+1, i+1+d, i+1+d+e, with first raw merge slot i and d,e positive. If either separation exceeds twice-deletion lock plus two old positions, the two groups of modified gap slots on its sides cannot both appear in a dependency window at that lock depth: the distance between their nearest modified gap slots is the old site separation minus one. Each isolated group has at most two deletions and is already binary at the two-deletion lock, hence remains binary. It is enough to check d,e up to 26 or 42 and each of 48 or 480 old start phases, respectively.

For a close triple, take old gaps from i through i+d+e+1 and merge exactly at the three deleted sites. The resulting exceptional block is updated together with the ordinary periodic row: at fold t its untouched neighbors are at reference slots i−t−1 and i+d+e+2. This preserves the actual finite perturbation, rather than repeating it periodically. The exhaustive check gives maximum locks 36 at (i,d,e)=(46,1,15) for 7# and 42 at (435,1,10) for 11# (zero-based). The unchanged portions needed for the respective prefix checks end at or before 179 and 227. Thereafter absolute differences preserve {0,2} and |1−0|=|1−2|=1.

For sharpness translate the witness window of a surviving nonbinary entry one fold before lock by a large multiple of the base primorial. Impose its three deleted sites on the three primes by CRT; that cell's old physical window is shorter than each extra prime, so no second deletion from any of the three can intrude. Take the translation beyond the retained sieve primes. This realizes the bad fold-35 tail cell for every specified triple of primes; it does not claim that 180 is the smallest sufficient prime cutoff.

## Replay

```js
function audit(ps,cap,B=100){
 let g=[2];for(const p of ps.slice(1)){let s=1,v=0;const h=[];for(let j=0;j<p;j++)for(const x of g){v+=x;s=(s+x)%p;if(s){h.push(v);v=0}}g=h;}
 const l=g.length, mod=i=>(i%l+l)%l, rows=[Uint8Array.from(g)], mx=[Math.max(...g)];
 for(let i=1;i<=B;i++){const r=rows.at(-1).map((x,k)=>Math.abs(x-rows.at(-1)[(k+1)%l]));rows.push(r);mx.push(Math.max(...r));}
 let best=0,win=[],bad=0;const X0=new Uint8Array(3*B),Y0=new Uint8Array(3*B);
 for(let d=1;d<=cap;d++)for(let e=1;e<=cap;e++)for(let i=0;i<l;i++){
  let X=X0,Y=Y0,h=0,v=0;
  for(let j=0;j<d+e+2;j++){v+=g[mod(i+j)];if(j!==0&&j!==d&&j!==d+e){X[h++]=v;v=0;}}
  let t=0;
  for(;;t++){
   if(mx[t]<=2&&X.subarray(0,h).every(a=>a<=2))break;
   if(t===B){bad++;break;}
   const r=rows[t];Y[0]=Math.abs(r[mod(i-t-1)]-X[0]);
   for(let j=1;j<h;j++)Y[j]=Math.abs(X[j-1]-X[j]);
   Y[h]=Math.abs(X[h-1]-r[mod(i+d+e+2)]);
   h++;[X,Y]=[Y,X];
  }
  if(t>best){best=t;win=[i,d,e]}
 }
 let span=0;for(let i=0;i<l;i++){let s=0;for(let j=0;j<best+4;j++)s+=g[mod(i+j)];span=Math.max(span,s)}
 const p=ps.at(-1);let n=1,j=0;while(n<=p)n+=g[j++%l];let prefix=n;
 for(let i=0;i<best+3;i++)prefix+=g[(j+i)%l];
 const N=ps.slice();for(let i=0;i<best+2;i++){N.push(n);n+=g[j++%l];}
 let a=N.slice(1).map((x,i)=>x-N[i]);for(let i=0;i<=best;i++){if(a[0]!==1)throw Error("prefix");a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));}
 return {ps,cap,bad,best,win,span,prefix};
}
const a=audit([2,3,5,7],26,50),b=audit([2,3,5,7,11],42,55);
if(JSON.stringify([a,b].map(q=>[q.bad,q.best,q.win,q.span,q.prefix]))!=="[[0,36,[46,1,15],180,179],[0,42,[435,1,10],238,227]]")throw Error("certificate");
```
