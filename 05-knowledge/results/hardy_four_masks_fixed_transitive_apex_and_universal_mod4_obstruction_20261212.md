# Four masks for a fixed transitive wing, and a mod-four obstruction for every wing

[Hadamard](https://github.com/eliottcassidy2000/math/commit/22596c374289ead98af3788d672d00d6795ff8ad) finds the sharp size of a *single* equal-weight one-apex bank good for every wing: 56 at n=55, 36 at n=34. If the wing is given first, the task is different. **A fixed transitive wing of any order n≥2 needs exactly four distinct masks.** Every fixed wing needs a multiple of four masks, and four suffice for all 33,866 labeled tournaments on orders two through six by exact census. Whether four always suffice is not proved here.

## Why the equal-weight budget is divisible by four

For a tournament T write h(T) for its Hamilton path count and P₂(T) for its ordered two-path cover count. Under independent fair apex contacts the mean is h(T)+P₂(T)/4: each endpoint insertion uses one contact, and a two-run internal insertion uses two. Moreover

    P₂(T)/2 = Σ_{unordered nonempty partitions {S,Sᶜ}} h(T[S]) h(T[Sᶜ]).

By Rédei's parity theorem each product is odd. The number of partitions is 2^(n−1)−1, odd for n≥2. The fair mean is therefore a half-integer with odd numerator. For every seam mask, the joined tournament also has an odd Hamilton path count by the same theorem. The sum of k observed counts is an integer congruent to k mod 2; if their average equals the stated half-integer, first k must be even, then k/2 must be even. This holds even with repeated masks and does not assume pairwise-independent contacts.

## Exact bank for a fixed transitive spine

Write x_i=1 if the apex points to the vertex in position i, and let C_ij count ordered two-path covers with first path ending at i and second starting at j. For a mask x together with its bitwise complement, summing the two joined Hamilton counts gives 2h(T)+w(cut x), where the unordered pair weight is w_ij=C_ij+C_ji. The endpoint terms sum to 2h(T), and each cut pair contributes exactly its two orders of internal insertion.

For the transitive spine, h(T)=1 and for i<j, C_ij=[j=i+1] while C_ji=2^(j−i−1). The first statement uses the unique prefix/suffix split with no leftover gap. In the second, the intervening positions can be freely assigned to either of the already sorted paths. Therefore w of a distance d is 2 for d=1, and 2^(d−1) for d≥2. Use the mask supported on position 3, the mask supported on positions 1,2,3, and both complements. For n≥4 their two cut weights are

    4+2^(n−3)      and      7·2^(n−3)−6.

The first adds both sides of position 3. The second sums 2^(j−i−1) over 1≤i≤3<j, then adds the unique adjacent reverse term. They sum to 2^n−2, which is P₂(T) because each nontrivial ordered vertex split yields one path cover. The bank thus gives exactly the fair mean. At n=3 use the empty mask and the three singleton masks (path counts 1,5,3,1); at n=2 take all four masks. In particular the transitive 55-wing and 34-wing each need four, but **not** one common four-mask design for all labeled wings.

## Replay

Subset dynamic programming independently builds wing endpoint counts and all two-path contacts. The pair-sum search requires four *different* masks. The spine identities are checked directly at lengths 4–9, with the proof covering every length.

```js
function h(T){
 let n=T.length,N=1<<n,H=Array.from({length:N},()=>Array.from({length:n},()=>new Uint32Array(n)));
 for(let i=0;i<n;i++)H[1<<i][i][i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(s>>i&1)for(let e=0;e<n;e++)if(H[s][i][e])for(let j=0;j<n;j++)if(!(s>>j&1)&&T[e][j])H[s|1<<j][i][j]+=H[s][i][e];
 const start=s=>H[s].map(r=>r.reduce((a,b)=>a+b,0));
 const end=s=>H[s].map((_,i)=>H[s].reduce((v,r)=>v+r[i],0));
 const F=N-1,C=T.map(r=>r.map(()=>0));
 for(let s=1;s<F;s++){const E=end(s),S=start(F^s);for(let i=0;i<n;i++)for(let j=0;j<n;j++)C[i][j]+=E[i]*S[j];}
 const A=start(F),B=end(F),p=C.flat().reduce((a,b)=>a+b,0);
 const vals=Array.from({length:N},(_,x)=>{
  let v=0;for(let i=0;i<n;i++){if(x>>i&1)v+=A[i];else {v+=B[i];for(let j=0;j<n;j++)if(x>>j&1)v+=C[i][j];}}return v;
 });
 if(vals.reduce((a,b)=>a+b,0)*4!==N*(4*A.reduce((a,b)=>a+b,0)+p))throw Error("mean");
 return vals;
}
function wing(n,t){let T=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){T[i][j]=1-(t&1);T[j][i]=t&1;t>>=1;}return T;}
function distinctFour(V){let g=4*V.reduce((a,b)=>a+b,0)/V.length,pairs=new Map();for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){let s=V[i]+V[j],a=pairs.get(g-s);if(a)for(let [x,y] of a)if(x!==i&&x!==j&&y!==i&&y!==j)return [i,j,x,y];if(!pairs.has(s))pairs.set(s,[]);pairs.get(s).push([i,j]);}return null;}
let out=[];
for(let n=2;n<=6;n++){let cases=1<<(n*(n-1)/2),fail=0;for(let t=0;t<cases;t++){let v=h(wing(n,t));if(v.some(x=>!(x&1)))throw Error("parity");if(!distinctFour(v))fail++;}
if(fail)throw Error("missing four-mask bank "+n);out.push([n,cases,fail]);}
for(let n=4;n<=9;n++){let v=h(wing(n,0)),M=v.length-1;
 if(v[4]+v[M^4]+v[7]+v[M^7]!== (1<<n)+2)throw Error("spine masks");}
console.log(out,h(wing(3,0)),distinctFour(h(wing(3,0))));

```
