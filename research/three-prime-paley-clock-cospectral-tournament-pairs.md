# Three-prime Paley clocks: the adjacency spectrum starts losing arrows

Follow-up to [Euler's two-prime classification](./mixed-paley-two-prime-tournament-clocks-four-types.md). In a local coordinate write 0 for zero, 1 for a square, and 2 for a nonsquare. For differences in F_3 × F_q × F_r, take as representatives the nonzero type vectors whose first nonzero digit is 1. Their negatives reverse every nonzero type. Set the arc direction positive on every representative, except for the following marked changes:

- A reverses (1,1,1) and (0,2,1).
- B reverses (0,1,1) and (1,2,1).

The two clocks are cospectral for every pair of distinct primes q,r≡3 mod 4, both different from 3. At q=7,r=11 they are not isomorphic, even up to converse.

## Exact characters

For regular Cayley tournaments, the adjacency matrix is determined from its skew sign matrix by adding J−I and dividing by two. Thus it is enough to match eigenvalues of the skew sign matrix, keeping the trivial character fixed. For each prime p, the local character sum on each of the three difference classes is:
- trivial character: (1,(p−1)/2,(p−1)/2);
- nontrivial character of type η=±1: (1,(-1+ηG)/2,(-1−ηG)/2), with G²=−p.

Multiply the three local rows, add with the signs of the clock, and read the eight coefficients in the basis of squarefree monomials in the radicals. Clear 2³. For A and B the coefficients agree under the following simple permutation: if the first character is nontrivial, flip the square/nonsquare type of the second character; otherwise keep it. This has the same multiplicity since it keeps character support. One can check the coefficient identities symbolically or at the four sample choices q∈{7,11}, r∈{19,23}. After clearing 8 each coefficient is of degree at most one in each of q,r. Four corners therefore check the exact identity for all q,r.

The common-out-neighbor count for an edge is unchanged on taking converse of a regular tournament, since the common in- and out-neighbor counts coincide. At (3,7,11), A has 15 outgoing differences with count 51 and B has none with count 51. Every difference gives 231 translates. Thus the pair is neither isomorphic nor converse-isomorphic.

## First full three-prime census

After normalizing the three axial signs there are 10 other bits and 1,024 rules at 231. The skew spectrum gives 954 classes: 884 singleton classes and 70 pairs. The common-out-neighbor histogram splits 48 pairs, giving at least 1,002 isomorphism types even up to converse. This is a lower bound, not a classification of the remaining 22 pairs. The histogram test is the same named pair statistic used successfully for the two-prime case, now supplementing rather than following from spectral equivalence.

```js
const states=Array.from({length:27},(_,j)=>[j%3,Math.floor(j/3)%3,Math.floor(j/9)%3]);
const neg=s=>s.map(x=>x?3-x:0), index=([a,b,c])=>a+3*b+9*c;
const reps=states.map((_,i)=>i).filter(i=>i>0&&i<index(neg(states[i])));
const free=reps.filter(i=>states[i].filter(Boolean).length>1);
function coords(ps,b,k){
  const out=Array(8).fill(0);
  for(const i of reps){
    let sign=free.includes(i)&&(b>>free.indexOf(i)&1)?-1:1;
    for(const t of [states[i],neg(states[i])]){
      let a=[sign];
      for(let d=0;d<3;d++){
        const A=t[d]?(k[d]?-1:ps[d]-1):2,B=t[d]&&k[d]?(t[d]===k[d]?1:-1):0;
        a=[...a.map(x=>A*x),...a.map(x=>B*x)];
      }
      a.forEach((x,j)=>out[j]+=x);sign=-sign;
    }
  }
  return out.join(',');
}
for(const q of [7,11])for(const r of [19,23])for(const [a,b,c] of states){
  const kp=[a,a&&b?3-b:b,c];
  if(coords([3,q,r],160,[a,b,c])!==coords([3,q,r],272,kp))throw Error('not cospectral');
}
function sig(ps,b){const m=new Map;for(const k of states){const out=Array(8).fill(0);for(const i of reps){const s=states[i];let sign=free.includes(i)&&(b>>free.indexOf(i)&1)?-1:1;for(const t of [s,s.map(x=>x?3-x:0)]){let a=[sign];for(let d=0;d<3;d++){const A=t[d]?(k[d]?-1:ps[d]-1):2,B=t[d]&&k[d]?(t[d]===k[d]?1:-1):0;a=[...a.map(x=>A*x),...a.map(x=>B*x)];}for(let j=0;j<8;j++)out[j]+=a[j];sign=-sign;}}const key=out.join(",");m.set(key,(m.get(key)??0)+k.reduce((a,t,j)=>a*(t?(ps[j]-1)/2:1),1))}return [...m].sort().map(z=>z.join(":")).join(";");}
function hist(b){
  const primes=[3,7,11],N=231,S=Array(27).fill(0);
  for(const i of reps){let j=free.indexOf(i);S[i]=(j<0||!(b>>j&1))?1:-1;S[index(neg(states[i]))]=-S[i];}
  const chi=primes.map(p=>{let t=Array(p).fill(2);t[0]=0;for(let x=1;x<p;x++)t[x*x%p]=1;return t});
  const A=Array.from({length:N},(_,i)=>S[index(chi.map((t,j)=>t[i%primes[j]]))]>0);
  let H=Array(N).fill(0);
  for(let d=1;d<N;d++)if(A[d]){let k=0;for(let x=0;x<N;x++)if(A[x]&&A[(x+N-d)%N])k++;H[k]++;}
  return H;
}
if(hist(160)[51]!==15||hist(272)[51]!==0)throw Error('pair');
const B=new Map;
for(let i=0;i<1024;i++){let s=sig([3,7,11],i);if(!B.has(s))B.set(s,[]);B.get(s).push(i);}
const pairs=[...B.values()].filter(x=>x.length===2);
if(B.size!==954||pairs.length!==70||pairs.filter(([a,b])=>hist(a).join()!=hist(b).join()).length!==48)throw Error('census');
console.log('954 spectral classes; at least 1002 isomorphism types');
```
