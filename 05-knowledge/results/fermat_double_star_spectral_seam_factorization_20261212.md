# A marked graph seam turns irreducible spectra into a factorization pencil

2026-12-12. [Hadamard's fixed-star count](https://github.com/eliottcassidy2000/math/commit/02fa6ae8418d7096b54dd935f420cd3a1e14fb16) is uniform; [Euclid's fixed quintic path count](https://github.com/eliottcassidy2000/math/commit/b3a56ed34a38e9a52aa4b61958b6406d6ed2d025) is not. For the double star, cut the edge between the two hubs rather than deleting a hub. One gets an exact all-degree factorization criterion and an exact inverse fiber from two marked edge readings.

## The marked edge and the census

Work over F_q for even q. Fix a labelled double star S_(a,b), with a leaves on the left hub and b on the right; all support edges have nonzero colors. The matrix C is symmetric, with arbitrary vertex diagonals. Write w for the square of the hub-to-hub contact. The squaring map is a bijection, so w can be counted instead of the original contact. For a prescribed monic irreducible P of degree a+b+2, set L and R to the monic products of the left and right leaf factors (X+x_i), respectively. Each bank must have distinct leaf values: repeated leaves on the same bank give a common linear factor to every relevant star determinant and hence to the full determinant. The same leaf value may occur on opposite banks.

Let A and B be the two star polynomials when the hub edge is absent. The exact marked-edge equation is

    P = A B + w L R.

Indeed on a tree a nonzero permutation term of a determinant uses only fixed vertices and disjoint transposed edges. Those not using the marked edge give A B. Those using it delete both hubs, giving w L R; signs disappear in characteristic two. In particular this cut identity holds for any tree edge, with L and R the respective root-deletion polynomials of its two components.

Conversely, choose ordered leaf marks distinct within each bank, a nonzero w, and an ordered monic factorization of P+wLR into degrees a+1 and b+1. This uniquely produces the weighted double star. Every factor of P+wLR is coprime to LR because P is irreducible of degree at least two. For example, on the left the coefficient of X^a in A minus the coefficient of X^(a-1) in L fixes the hub diagonal (for a=0 the coefficient of the missing term is zero). For each root x_i of L the squared leaf contact is A(x_i)/L'(x_i), nonzero. Interpolation and monicity recover A exactly, and similarly for B. No squarefreeness or coprimality between A and B is needed.

If d_k(H) counts monic degree-k divisors with multiplicities allowed in the divisor (each divisor counted once), the answer on the fixed ordered support is therefore

    N(P) = a! b! sum_[L,R] sum_[w != 0] d_(a+1)(P+wLR),

with L,R squarefree split monics of degrees a,b. In particular there are no such realizations if max(a,b)>q. Keeping deg gcd(L,R) stratifies the count by the number of shared leaf values.

## Two readings give an exact inverse fiber

Hold the double star fixed except for the hub contact. At two distinct squared colors w1,w2 (one can be zero), write the observed polynomials P1,P2. Then

    G = LR = (P1+P2)/(w1+w2),
    H = AB = P1+w1 G.

Assume this pair arises on the stated support, and some member H+wG of the pencil is irreducible. Then H is coprime to G. The number of labelled boards apart from the now-variable hub edge is exactly

    a! b! * binomial(a+b-2c, a-c) * d_(a+1)(H),

where c is the number of double roots of G. The double roots must be shared; of the a+b-2c simple roots, choose a-c for the left bank and send the rest right. Order each bank. Any degree-(a+1) divisor of H gives A and forces B; all leaf contacts are then nonzero by the proof above. Thus two readings detect cross-bank overlap but not which bank gets which simple root, nor how H splits. In the binary palette the two readings necessarily use deletion and the one nonzero squared color. The ambiguity here is for marked, labelled matrices, not a count of unmarked isomorphism classes.

## Forgetting the labels of the weighted double star

For a,b≥1, the automorphism group of the underlying support has order a!b! if a≠b and 2a!b! if a=b. Its action on realizations of an irreducible target is free. A nontrivial permutation within one star cannot fix the distinct leaf diagonals. If a=b and a stabilizer exchanges the two hubs, then L=R and A=B, so P=A²+wL²=(A+√w L)². This contradicts irreducibility. Divide the labelled census by that group order to count the weighted graph types; for example the F4 fork totals become 39, 41, 43, 45. The same division applies to the two-read inverse fiber if the measured edge is retained but not its endpoint ordering: the assumed irreducible pencil member rules out the same stabilizers. This does not identify isomorphisms that forget the tournament encoding's two banks.

## Finite censuses

Each entry is “realizations on a fixed labelled support : number of irreducible targets.”

- F2, S_(1,2): 0:2, 2:4. Every realization shares one leaf value across the two hubs; disjoint leaf banks cannot fit in F2.
- F4, S_(1,1): 36:60, agreeing with the quartic path law. Nonetheless the ordered pairs (disjoint, overlapping) are (28,8) for 12 targets and (24,12) for 48.
- F4, S_(1,2): 78:36, 82:72, 86:72, 90:24. Even the same total does not determine the overlap split: X^5+X+α has (42,44), but X^5+X^3+αX^2+X+α has (36,50), with α²+α+1=0.
- F4, S_(2,2): 144:36, 160:96, 176:48, 192:224, 208:48, 240:128, 256:48, 272:12, 320:24, 336:6.
- F8, S_(1,2): 2390:56, 2398:1512, 2406:2408, 2414:2072, 2422:504.

The replay below compares the factorization census against 1,085,216 literal weighted matrices using their full matching sums; the larger F8 row uses just the factorization census. For F4 S_(1,2) it also matches every one of 4,608 inverse fibers (keyed by one irreducible member, its hub color, and the two recovered products) against the binomial times divisor expression.

## What this means for the matrix–tournament dictionary

The symmetric matrix C embeds as cross-boundary contacts in the alternating matrix B_C=[[0,C],[C,0]] on two marked copies of the vertex set, including the cross-copy matching entries for original diagonals. In characteristic two, det(XI−B_C)=det(XI−C)^2: the diagonal subspace (z,z) and its quotient both carry C. Thus the graph's half-characteristic is exactly the original spectrum. With binary contacts these are flips from a fixed marked cross-edge tournament convention; the within-bank orientations can be held fixed. This is not reduction of the ordinary signed tournament adjacency modulo two, which would erase all orientations. The formula lives on the specified symmetric cross-cut and reads the duplicated seam, not on the forgotten tournament class.

This gives a finite sewing identity in which polynomial multiplication is *one* part of the interface and shared-root multiplicity is separately observable. It does not construct an absolute shtuka or descend the marked cut to an intrinsic unlabelled invariant.

## Replay

Field elements are in the polynomial basis (moduli 3, 7, 11 for F2, F4, F8). Coefficient arrays are constant-first. The literal route counts weighted matchings rather than using the factorization pencil. The inverse-fiber replay is done on the fork, where both overlap modes occur, and their split is not determined by the total.

```js

function scan(q,mod,a,b,literal=false){
 const mul=(x,y)=>{let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&q)x^=mod;}return z;};
 const m=Array.from({length:q},(_,x)=>Array.from({length:q},(_,y)=>mul(x,y)));
 const d=a+b+2, mask=q-1, bits=Math.log2(q);
 const arr=(x,n)=>Array.from({length:n},(_,i)=>(x>>(bits*i))&mask);
 const id=(v)=>v.reduceRight((s,x)=>(s<<bits)|x,0);
 const prod=(u,v)=>{const r=Array(u.length+v.length-1).fill(0);for(let i=0;i<u.length;i++)for(let j=0;j<v.length;j++)r[i+j]^=m[u[i]][v[j]];return r;};
 const sc=(u,x)=>u.map(c=>m[c][x]);
 const divs=Array.from({length:1+(d>>1)},(_,j)=>Array.from({length:q**j},(_,c)=>[...arr(c,j),1]));
 const isDiv=(p,g)=>{p=p.slice();const k=g.length-1;for(let j=p.length-1;j>=k;j--){const r=p[j];for(let i=0;i<k;i++)p[j-k+i]^=m[r][g[i]];}return !p.slice(0,k).some(Boolean);};
 const P=Array.from({length:q**d},(_,i)=>[...arr(i,d),1]).filter(p=>!divs.slice(1).some(t=>t.some(g=>isDiv(p,g))));
 const banks=(sz)=>Array.from({length:q**sz},(_,i)=>arr(i,sz)).filter(x=>new Set(x).size===sz).map(x=>[x,x.reduce((p,r)=>prod(p,[r,1]),[1])]);
 const L=banks(a),R=banks(b);
 const factor=new Uint16Array(q**d);
 for(const A of divs[a+1])for(let j=0;j<q**(b+1);j++)factor[id(prod(A,[...arr(j,b+1),1]).slice(0,-1))]++;
 const counts=new Map(), countPairs={};let check=0;
 for(const p of P){const sum=Array(Math.min(a,b)+1).fill(0);
   for(const [u,l] of L)for(const [v,r] of R){const overlap=u.filter(x=>v.includes(x)).length;const z=prod(l,r);
    for(let w=1;w<q;w++){sum[overlap]+=factor[id(p.map((c,i)=>c^m[w][z[i]||0]).slice(0,-1))];check++;}
   }
   counts.set(id(p.slice(0,-1)),sum);const k=sum.join(",");countPairs[k]=(countPairs[k]||0)+1;
 }
 let brute=0;const inventory=new Map();
 if(literal){
  const T=new Map(), edges=[[0,1],...Array.from({length:a},(_,i)=>[0,2+i]),...Array.from({length:b},(_,i)=>[1,2+a+i])];
  const match=[];for(let S=0;S<1<<edges.length;S++){let used=0,ok=true;for(let j=0;j<edges.length;j++)if(S>>j&1){let part=(1<<edges[j][0])|(1<<edges[j][1]);if(used&part){ok=false;break;}used|=part;}if(ok)match.push([S,used]);}
  for(let ds=0;ds<q**d;ds++){const H=arr(ds,d);const ol=H.slice(2,2+a).filter(x=>H.slice(2+a).includes(x)).length;
   for(let ws=0;ws<(q-1)**edges.length;ws++){let v=ws;const W=edges.map(()=>{const x=1+v%(q-1);v=Math.floor(v/(q-1));return m[x][x];});let f=Array(d+1).fill(0);
    for(const [S,U] of match){let term=[1];for(let i=0;i<d;i++)if(!(U>>i&1))term=prod(term,[H[i],1]);let s=1;for(let i=0;i<W.length;i++)if(S>>i&1)s=m[s][W[i]];term.forEach((x,i)=>f[i]^=m[s][x]);}
    brute++;const k=id(f.slice(0,-1));if(counts.has(k)){if(!T.has(k))T.set(k,Array(Math.min(a,b)+1).fill(0));T.get(k)[ol]++;if(a===1&&b===2&&q===4){const g=id(H.slice(2).reduce((p,r)=>prod(p,[r,1]),[1]));const z=id(f.map((c,i)=>c^m[W[0]][arr(g,a+b+1)[i]||0]).slice(0,-1));const token=[k,W[0],g,z].join(':');inventory.set(token,(inventory.get(token)||0)+1);}}
   }
  }
  for(const [k,v] of counts)if(String(v)!==String(T.get(k)||v.map(()=>0)))throw Error("literal mismatch "+k);
 }
 const fact=n=>n<2?1:n*fact(n-1), bin=(n,k)=>fact(n)/fact(k)/fact(n-k); let inverse=0;for(const [key,n] of (a===1&&b===2&&q===4?inventory:[])){const [k,w,g,z]=key.split(':').map(Number);const G=arr(g,a+b+1);const c=Array.from({length:q},(_,x)=>x).filter(x=>isDiv(G,prod([x,1],[x,1]))).length;const predicted=fact(a)*fact(b)*bin(a+b-2*c,a-c)*factor[z];if(predicted!==n)throw Error('inverse mismatch '+key);inverse++;} const hist={};for(const [k,v] of counts){const s=v.reduce((x,y)=>x+y,0);hist[s]=(hist[s]||0)+1;}
 const witnesses={};for(const [k,v] of counts){const s=v.reduce((x,y)=>x+y,0);witnesses[v.join(',')]??=[...arr(k,d),1];}
 return {q,a,b,irreducibles:P.length,check,brute,inverse,hist,countPairs,witnesses};}

for(const args of [[2,3,1,2,true],[4,7,1,1,true],[4,7,1,2,true],
                   [4,7,2,2,true],[8,11,1,2,false]]) console.log(scan(...args));
```
