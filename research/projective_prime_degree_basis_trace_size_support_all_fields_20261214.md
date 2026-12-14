# Naming the basis trace: exact size gain in prime-degree Frobenius banks

Let \(q\) be any prime power, \(\ell\ne\mathrm{char}(\mathbf F_q)\) a prime extension degree, and reserve all rational sites. Compare a coordinate rule unchanged under every normal-basis change with one unchanged under every **trace-one** normal-basis change. Both size supports have an exact two-state decoder, even when the blind coefficient sets have holes. Moreover:

**For \(q\ge4\), naming the generator's trace changes the feasible sizes except when \(\ell=q-1\) is prime.** For \(q=2,3\) the supports agree in every such prime degree. This compares only size support, not physical banks, mark inventories or projective chart descent.

The ingredients are the [full gcd rule](https://github.com/eliottcassidy2000/abstract-structures/blob/68025f7303751de4481b4ce781969a3023181304/cards/marked-ray-escape/frobenius-necklace-normal-basis-change-orbits.md), the [trace-normalized splitting rule](https://github.com/eliottcassidy2000/math/blob/a76d70c1d2b24302d2cd9ef2a2637770a8033a6e/research/frobenius_trace_normalized_basis_blind_strata_and_single_cycle_classification.md), and the earlier [two-state interval decoder](https://github.com/eliottcassidy2000/math/blob/77e900f403e3bf1d4619cfa79729372e942ebe41/research/projective_basis_blind_prime_degree_two_state_support_count_20261214.md). The extension beyond \(q=3\) uses a divisibility property, not an assumption that blind coefficients fill intervals.

## Carries see one residue in the holey digit stock

Write \(f=\operatorname{ord}_{\ell}(q)\), \(r=(\ell-1)/f\), \(B=q^f-1\), \(g=q-1\), \(N_j=\binom rj\). After dividing bank size by \(B\), use weight \(B^{j-1}\) at position \(j\). At that weight the \(N_j\) active-factor supports yield blind coefficients \(a+gb\) with \(0\le a,b\le N_j\). Under trace normalization the second type splits into \(g\) equal atoms, so the coefficients instead fill \([0,qN_j]\).

Suppose the low digits already read allow carries \([0,U]\). Adding the blind coefficient gives \([0,N_j+U]+g[0,N_j]\). If \(N_j+U\ge g-1\), this is an interval. Otherwise membership is determined by a residue condition inside the same bounding interval. Crucially \(g\mid B\), so \(d+Bc'\) has one fixed residue mod \(g\) as the outgoing carry \(c'\) varies. Thus the next digit \(d\) is allowed iff
\[
 d\le U+qN_j,\qquad d\bmod g\le N_j+U .
\]
Whenever allowed, the full outgoing carry interval is \([0,\lfloor(U+qN_j-d)/B\rfloor]\). The trace-normalized rule just drops the second test. This gives two possible upper endpoints per layer exactly as in the interval decoder, relative to the same maximal upper bound \(H_j\) obtained by feeding digit zero.

For transition multiplicities, intersect the old interval of candidate digits with the residue range \(0,\ldots,\min(g-1,N_j+U)\) mod \(g\). The number in \([0,x)\) is \(\lfloor x/g\rfloor w+\min(x\bmod g,w)\), where \(w=\min(g,N_j+U+1)\). The same formula has a direct inverse by division by \(w\), so count and unrank still cost \(O(r)\) arithmetic operations, with no digit loop. To trace back a blind witness for input sum \(y=d+Bc'\), set \(b=\min(N_j,\lfloor y/g\rfloor)\); the residual lies in \([0,N_j+U]\). Split this residual between a coefficient at most \(N_j\) and a preceding carry at most \(U\). This chooses actual stratum counts without choosing a normal basis.

## When the trace mark does nothing to the size support

For \(q\le3\) every stock already fills its interval. For \(q\ge4\) and \(r<q-2\), the first digit \(d=r+1<g\) is allowed with the trace mark but forbidden blind. If \(r\ge q-2\), then each position \(j<r\) already has \(N_j\ge r\) and no holes. The last position has \(N_r=1\). Equality holds iff every reachable incoming upper carry \(U\) there is at least \(q-3\): if a smaller \(U\) occurs, \(d=U+2<g\) is a lost digit at that very prefix.

To evaluate this criterion, the maximal last incoming carry is
\[
 H=\left\lfloor q\sum_{i=1}^{r-1}\binom ri B^{-i}\right\rfloor
   < q(e^{1/f}-1),
\]
using \(r/B<1/f\) because \(\ell\mid B\). If \(q\ge5,f\ge3\), this is smaller than \(q-3\) (already \(5(e^{1/3}-1)<2\)). If \(f=2\) then \(\ell\mid q+1\) and \(r/B\le1/(2(q-1))\); this gives \(H=0\) for \(q\ge4\). For \(q=4\), \(f\ge5\) likewise gives \(H=0\). At \(q=4,f=3,4\), the possible primes of the correct order are respectively 7 and 17, and direct substitution gives \(H=0\). Thus equality requires \(f=1\). Then \(r=\ell-1\le q-2\), so \(r\ge q-2\) forces \(\ell=q-1\); conversely in that case \(q r/B>q-2\) alone gives \(H\ge q-2\), and both permissible upper carries \(H,H-1\) suffice.

| base \(q\) | extension degree | fully blind sizes | trace-normalized sizes |
|---:|---:|---:|---:|
| 4 | 3 | 21 | 21 |
| 4 | 5 | 36 | 45 |
| 7 | 3 | 24 | 57 |
| 8 | 7 | 299,593 | 299,593 |
| 25 | 13 | 277,568,815,104 | 41,989,495,656,576 |

The equality at \(q=4,\ell=3\) does not mean the trace mark preserves every atom: here the lower-digit carries fill precisely the places where the last raw coefficient stock is sparse. The replay checks count, unrank and coefficient witnesses against 599,680 explicit reachable sizes.

```js

function codecs(q,p,marked){
 q=BigInt(q);const P=BigInt(p),g=q-1n,lo=(a,b)=>a<b?a:b,hi=(a,b)=>a>b?a:b;
 let f=0,x=1n;do{x=x*q%P;if(++f>=p&&x!==1n)throw Error("invalid prime pair");}while(x!==1n);
 const B=q**BigInt(f)-1n,r=(p-1)/f,N=[],K=[],H=[0n],T=[];
 let b=1n;for(let j=1;j<=r;j++){b=b*BigInt(r+1-j)/BigInt(j);N.push(b);K.push(q*b);}
 const prefix=(x,w)=>x/g*w+lo(x%g,w);
 for(let j=0;j<r;j++){
  const z=H[j]+K[j],h=z/B;H.push(h);T[j]=[[],[]];
  for(let e=0;e<2;e++)if(H[j]>=BigInt(e)){
   const U=H[j]-BigInt(e),Q=U+K[j],w=marked?g:lo(g,N[j]+U+1n);
   for(let d=0;d<2;d++){
    const v=h-BigInt(d);if(v<0n)continue;
    const a=hi(0n,Q-B*v-(B-1n)),b=lo(B-1n,Q-B*v);
    if(a<=b&&prefix(b+1n,w)>prefix(a,w))T[j][e].push([d,a,b,w]);
   }
  }
 }
 const S=Array(r+1);S[r]=[H[r]+1n,H[r]];
 for(let j=r-1;j>=0;j--)S[j]=[0,1].map(e=>T[j][e].reduce((s,[d,a,b,w])=>s+(prefix(b+1n,w)-prefix(a,w))*S[j+1][d],0n));
 function unrank(k){
  k=BigInt(k);if(k<0n||k>=S[0][0])return null;let e=0,res=0n,x=1n;
  for(let i=0;i<r;i++){
   let ok=false;for(const [d,a,b,w] of T[i][e]){
    const v=S[i+1][d],cnt=(prefix(b+1n,w)-prefix(a,w))*v;
    if(k>=cnt){k-=cnt;continue;}
    const z=prefix(a,w)+k/v,u=z/w*g+z%w;
    res+=u*x;x*=B;k%=v;e=d;ok=true;break;
   }
   if(!ok)throw Error("unrank");
  }return res+x*k;
 }
 function witness(n){
  n=BigInt(n);if(n<0n)return null;let U=0n;
  const digits=[],upp=[0n];for(let j=0;j<r;j++){
   const d=n%B;n/=B;if(d>U+K[j]||!marked&&d%g>N[j]+U)return null;
   U=(U+K[j]-d)/B;digits.push(d);upp.push(U);
  }
  if(n>U)return null;
  const W=[];for(let j=r-1;j>=0;j--){
   const z=B*n+digits[j];
   if(marked){n=hi(0n,z-K[j]);W[j]=z-n;}
   else{const b=lo(N[j],z/g),u=z-g*b;n=hi(0n,u-N[j]);W[j]=[u-n,b];}
   if(n>upp[j])throw Error("predecessor");
  }
  return W;
 }
 return {f,r,B,N,K,total:S[0][0],unrank,witness};
}
function check(q,p,marked){
 const A=codecs(q,p,marked);let S=new Set([0n]),b=1n,g=BigInt(q-1);
 for(const k of A.N){
  const T=new Set();for(const x of S)
   if(marked){for(let n=0n;n<=BigInt(q)*k;n++)T.add(x+b*n);}
   else{for(let a=0n;a<=k;a++)for(let c=0n;c<=k;c++)T.add(x+b*(a+g*c));}
  S=T;b*=A.B;
 }
 if(A.total!==BigInt(S.size))throw Error("count");
 const seen=new Set();for(let z=0n;z<A.total;z++){
  const n=A.unrank(z),w=A.witness(n);if(!S.has(n)||seen.has(n)||!w)throw Error("witness");
  let v=0n;w.forEach((c,i)=>{if(marked?(c<0n||c>A.K[i]):c.some(a=>a<0n||a>A.N[i]))throw Error("cap");
                        v+=(marked?c:c[0]+g*c[1])*A.B**BigInt(i);});
  if(v!==n)throw Error("weight");seen.add(n);
 }return S.size;
}

const examples=[[2,7],[3,5],[4,3],[4,5],[5,3],[7,3],[8,7],[9,5],[11,2]];
if(examples.reduce((s,[q,p])=>s+check(q,p,false)+check(q,p,true),0)!==599680)
 throw Error("support");
if(codecs(25,13,false).total!==277568815104n||codecs(25,13,true).total!==41989495656576n)
 throw Error("large support");
```
