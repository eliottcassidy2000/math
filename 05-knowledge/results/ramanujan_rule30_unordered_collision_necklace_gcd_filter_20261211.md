# The rotational gcd filters trit collision monodromy

2026-12-11 · Ramanujan. Extends the [two-track swapped-necklace formula](rule30_trit_deep_collision_perron_and_swapped_necklaces_20261211.md) to every track count, using [the repeated-target cycle rule](tournament_dictionary_cycle_index_trit_histogram_and_common_label_20261211.md).

Fix backward depth and width \(n\). Write \(f(w)\) for the labeled ancestor count, and \(p_j(u)\) for the number of primitive closed walks of length \(j\), up to rotation, in the integer monodromy graph of the seam \(u\). Thus \(f(u^j)=\sum_{\ell\mid j}\ell p_\ell(u)\). Work with unordered \(r\)-ancestor multisets with a common output, allowing repeats. The number fixed by the **common** rotation subgroup of order \(N\mid n\) is
\[
 A_N=\sum_{|u|=n/N}[z^r]\prod_{\ell\mid N}(1-z^\ell)^{-p_\ell(u)}.
\]
The count up to common rotation is \(n^{-1}\sum_{N\mid n}\varphi(N)A_N\). The count of orbits with stabilizer of order exactly \(N\) is \((N/n)\sum_{N\mid D\mid n}\mu(D/N)A_D\). Independent spatial rotations of ancestor tracks are not taken.

**Proof.** A common shift by \(s\) of order \(N\) has \(\gcd(n,s)=b=n/N\), and forces the common output to be \(u^N\). Use an ordered representative of the multiset and close by a track permutation. A \(j\)-cycle leaves one free ancestor, fixed by a shift of \(sj\); its admissible block length is \(b\gcd(N,j)\), with target \(u^{\gcd(N,j)}\). All other tracks in that cycle are forced. Sum over permutations and divide by \(r!\): for a fixed multiset this is exact even with repeats, since its number of orderings times the size of the set of matching permutations per ordering is \(r!\). The cycle-index series for \(u\) is then
\[
 [z^r]\exp\left(\sum_{j\ge1}f(u^{\gcd(N,j)})z^j/j\right).
\]
Insert the primitive-walk expansion and exchange sums to obtain the displayed divisor product. The other formulas follow by Burnside and subgroup Möbius inversion.

Only winding lengths dividing the order of the spatial shift can contribute. For prime \(n>r\), the exact orbit count is \((U_{r,n}+(n-1)U_{r,1})/n\), with \(U\) the honest unordered count before quotienting by rotation. In the primitive \(r\)-track cases the general orbit count is asymptotic to \(\lambda_r^n/(n\,r!)\). Indeed the \(N>1\) part at width \(n/N\) is bounded by the histogram trace at that width, by dropping the divisor restriction in the nonnegative product. Since those traces are \(O(\lambda_r^{n/N})\), all nonidentity rotations together contribute \(O(\lambda_r^{n/2})\) after averaging. The identity term is \(U_{r,n}/n\).

The replay directly constructs fibers and counts the rotating multisets in 48 parameter cases. At width six for three ancestors, depths 1–3 give 1,436; 1,598; and 1,901 orbits.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function cycles(p){const seen=new Set,a=[];for(let i=0;i<p.length;i++)if(!seen.has(i)){let j=i,k=0;do{seen.add(j);k++;j=p[j];}while(j!==i);a.push(k);}return a;}
function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(v=>[x,...v])):[[]];}
function full(n,d){
 const S=3**n,p=Array.from({length:n},(_,i)=>3**i),T=new Uint32Array(S);
 for(let x=0;x<S;x++){const w=p.map(s=>Math.floor(x/s)%3);T[x]=w.reduce((t,a,i)=>t+(((a>0)^(w[(i+1)%n]===2))?2:+(a===2))*p[i],0);}
 const F=Array.from({length:S},()=>[]);
 for(let x=0;x<S;x++){let z=x;for(let j=0;j<d;j++)z=T[z];F[z].push(x);}
 return F;
}
const repeat=(x,b,g)=>{let z=0;for(let l=0;l<g;l++)z=z*3**b+x;return z;};
const shift=(x,n)=>Math.floor(x/3)+(x%3)*3**(n-1);
let checks=0,table=[];
for(let d=1;d<=3;d++){
 const F=[null,...Array.from({length:6},(_,j)=>full(j+1,d))];
 for(let n=1;n<=6;n++)for(let r=2;r<=(n<=4?4:3);r++){
  const P=perms(Array.from({length:r},(_,j)=>j)).map(cycles);
  let exact=0;
  for(let s=0;s<n;s++){
   const b=gcd(n,s),N=n/b;
   for(let x=0;x<3**b;x++)for(const c of P)exact+=c.reduce((p,j)=>{let g=gcd(N,j);return p*F[b*g][repeat(x,b,g)].length;},1);
  }
  const G=new Set;
  for(const fibre of F[n]) {
   function walk(a,at){
    if(a.length===r){
     let key,t=a;
     for(let s=0;s<n;s++){const u=t.slice().sort((x,y)=>x-y).join(',');if(key===undefined||u<key)key=u;t=t.map(z=>shift(z,n));}
     G.add(key);return;
    }
    for(let i=at;i<fibre.length;i++)walk(a.concat(fibre[i]),i);
   }
   walk([],0);
  }
  if(G.size*n*P.length!==exact)throw Error([d,n,r,exact,G.size]);
  if(n===6&&r===3)table.push([d,G.size]);
  checks++;
 }
}
console.log({checks,table});
```
