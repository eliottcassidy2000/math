# Batch contact decoding with marked four-vertex comparisons

[The cap-two first-hit map](https://github.com/eliottcassidy2000/math/commit/dd114d872054720e8ea2ad9d6444546ed0ee2c02), [Euler's block inverse](https://github.com/eliottcassidy2000/abstract-structures/commit/208452b6644e650afd0befd38df4d75c382959bc), and [Parmenides's all-width formula](https://github.com/eliottcassidy2000/abstract-structures/blob/37d2053dff357de76e1c29bc5491c8eb5ec07354/abstract-concepts/gilbreath-four-vertex-all-width-contact-inverse.md) distinguish zero from cancellation. [Lagrange's batched result](https://github.com/eliottcassidy2000/math/commit/6e4a1b92e21bc5629401b37622db07fcdeed83b6) prices reading individual wall flags. Here the primitive read is different: compare **two** wall flags by a marked four-vertex XOR. This is a proposed observation model, not an assertion that such comparisons are free in an arithmetic proof.

## One marked gate per swap-and-merge

Use the archived [four-vertex duad chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-four-tournament-xor-contact.md): cross-duad arcs point forward except 3→2, and the input bits reverse the duads 1–2 and 3–4. Exactly two triangles can occur, one for each reversed duad, so the parity of the triangle count is XOR. Keep the duads marked: inputs 00 and 11 give the same output yet have zero and two triangle witnesses respectively.

On a parity-zero episode with zero initial contribution, the delayed boundary-contact series Y satisfies
```
Y(z) = z^r (1+z)^(-r) X(z).
```
For eligible s, X_s is the XOR of Y_(s+r−j) over submasks j of r, treating flags before this episode as zero. This follows from multiplying by (1+z)^r. In circuit form apply one layer with delay 2^a for each set bit a of r; every node is the marked duad gate just described. The formula is unchanged for arbitrary r, and requires neither an independent-path assumption nor use of flags after the odd reset. The oldest folded flags, if in the first r ticks of an episode, are known zero. Late enough within an all-even synthetic cap-two episode all the taps are independently free: the contact-to-wall map is triangular with leading coefficient one, and an all-even right color trace with zero initial interior realizes any prescribed contact word. Full top rows realizing such finite traces can also be built by triangular Pascal inversion.

## Exactly how many noiseless comparisons for a batch?

Take m consecutive contacts late enough in one all-even episode that all n=m+r involved time flags can be free; consider all flags in this window, including possible unused ones. Let P be the least power of two at least r and Q the largest power of two at most r. **If n≥P, the exact number of pair comparisons is n−Q**, even with noiseless adaptivity.

Indeed, view queried comparisons as edges on time slots. Undetectable perturbations are the independent constant flips on components. Every component indicator must therefore lie in the kernel of the m inverse parities, i.e. satisfy Δ^r u=0 throughout the finite window. Any such finite word extends by that recurrence; since Δ^P=1+E^P, it is P-periodic. If r<P, Δ^(P−1) also annihilates it, and on P-periodic words this operator sums all P positions. Each nonzero component therefore occupies at least two slots in the first P positions. There are at most P/2=Q components. For r=P, there are at most P=Q components since each nonzero period meets those positions. So any recovering graph has at least n−Q edges. For adaptive comparisons this applies on each transcript: flipping constants on components of that transcript preserves all observed replies and hence the entire adaptive path. Conversely make one tree on each congruence class modulo Q. Their indicators solve Δ^Q u=0, hence Δ^r u=0, and the n−Q comparisons recover the contact vector. Example: width 3 and four contacts give seven flags and five comparisons, rather than seven individual reads.

## Fixed comparison bank with adversarial errors

For a batch map C, tag time slot i by the column vector C_i. All target parity rows have even weight. Flip a subset of flags: it changes some answer iff the XOR of its tags is nonzero, and it changes exactly the replies on its graph cut. Thus a fixed comparison graph corrects e lies precisely when every cut with nonzero tag sum has at least 2e+1 edges, counting repeats. A [Gomory–Hu tree with subtree tags](https://github.com/eliottcassidy2000/math/commit/8d52fa05060d411cbe6016a9c0728b855c9be54d) finds the minimum such cut: a nonzero cut tag forces some crossing tree edge to have a nonzero fundamental-cut tag, by the same conserved-flow identity in F₂^m. This verifies a proposed bank; it does not solve optimal adaptive querying.

In the **unrestricted** fixed pair model the exact count for e≥1 is e·N+ceil(N/2), where N is the number of nonzero tags, provided N>0. Each active single-slot cut must have degree at least 2e+1, giving the lower bound. On the N active slots take e copies of a cycle (a two-slot cycle uses parallel edges), plus antipodal chords incident to every slot. For N even these are the perfect matching at distance N/2. For N=2h+1 odd pair i with i+h for 0≤i<h, then join 2h to h. There are ceil(N/2) chords. Any cut with more than two crossings of the base cycle already has at least 2e+1 edges; a cut with exactly two has a contiguous smaller side of at most floor(N/2) slots. Every slot there has a chord and none of its chords can lie wholly inside that shorter interval. Thus every nontrivial active cut has at least 2e+1 comparisons, stronger than needed. Zero-tag slots can be omitted. For e=0 use the preceding exact batch formula, not the cycle construction. This theorem assumes every pair among the active wall marks is available and repetitions are allowed.

## Prime boundary

The contact discussion needs only late eligible height-two contacts after a certified cap-two restart, not the whole disjoint-triangle wedge. Recovering contacts more efficiently is not excluding them on actual primes. Preserve the two high-bit gate inputs and their time alignment even when the XOR class alone says zero. Replay checks 210,992 decodes in cap-two zero episodes, 1,080 forced boundary inputs, and 65 batch parameters against exact subset-partition enumeration.

```js
let rng=1795;function ran(n){rng=(Math.imul(rng,1664525)+1013904223)>>>0;return (rng>>>10)%n;}
function gate(x,y){
 const flip=[x,0,0,1,0,y],e=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
 const M=Array.from({length:4},()=>Array(4).fill(0));
 e.forEach(([a,b],i)=>{if(flip[i])[a,b]=[b,a];M[a][b]=1});
 let count=0;for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(let c=b+1;c<4;c++)
  count+=M[a][b]*M[b][c]*M[c][a]+M[a][c]*M[c][b]*M[b][a];
 return count&1;
}
const sub=r=>{const a=[];for(let s=r;;s=(s-1)&r){a.push(s);if(!s)return a}};
let tests=0,ext=0;
for(let k=0;k<500;k++){
 const X=[Array.from({length:74},()=>ran(3))];for(let t=1;t<=54;t++)X.push(X.at(-1).slice(1).map((v,j)=>Math.abs(v-X.at(-1)[j])));
 let a=-1;
 for(let t=0;t<X.length;t++){
  if(X[t][0]===1){a=t+1;continue;}
  if(a<0)continue;
  for(let r=1;r<=16;r++){
   let z=0;for(const j of sub(r))if(t-j>=a)z=gate(z,+(X[t-j][0]===2));
   if(z!==(t-r>=a?+(X[t-r][r]===2):0))throw Error(JSON.stringify([k,t,r,a,z]));
   tests++;
  }
 }
}
for(let r=1;r<=12;r++)for(let m=1;m<=12;m++){
 const x=Array.from({length:m+1},()=>ran(2)), q=Array(r).fill(0),y=[];
 for(let t=0;t<=m+r;t++){
  y.push(q[0]);for(let i=0;i<r;i++)q[i]=gate(q[i],i+1<r?q[i+1]:(x[t]??0));
 }
 for(let s=0;s<=m;s++){
  let z=0;for(const j of sub(r))z=gate(z,y[s+r-j]);if(z!==x[s])throw Error('forced');ext++;
 }
}
console.log({tests,ext});
let batches=0,example=[];
for(let r=1;r<=8;r++)for(let m=1;m+r<=13;m++){
 const n=m+r,A=2**Math.ceil(Math.log2(r)),Q=2**Math.floor(Math.log2(r));
 if(n<A)continue;
 const tag=Array(n).fill(0);
 for(let s=0;s<m;s++)for(const j of sub(r))tag[s+r-j]^=1<<s;
 const X=Array(1<<n).fill(0),F=Array(1<<n).fill(-Infinity);F[0]=0;
 for(let S=1;S<1<<n;S++){const b=S&-S;X[S]=X[S^b]^tag[Math.log2(b)];}
 for(let S=1;S<1<<n;S++){
  const b=S&-S;for(let T=S;T;T=(T-1)&S)if((T&b)&&!X[T])F[S]=Math.max(F[S],1+F[S^T]);
 }
 if(F.at(-1)!==Q)throw Error([r,m,n,A,Q,F.at(-1)]);batches++;
 if(r===3&&m===4)example=[r,m,n-Q];
}
console.log({batches,example});
```

### Fixed noisy construction check

This independently enumerates all 262,016 nontrivial cuts for 2 through 15 active slots and one through four lies, with parallel comparison edges counted by their multiplicities.

```js
let cuts=0;
for(let n=2;n<=15;n++)for(let e=1;e<=4;e++) {
 const H=[];
 for(let j=0;j<n;j++)H.push([j,(j+1)%n,e]);
 const h=n>>1;for(let j=0;j<h;j++)H.push([j,j+h,1]);if(n%2)H.push([n-1,h,1]);
 if(H.reduce((s,a)=>s+a[2],0)!==e*n+Math.ceil(n/2))throw Error('count');
 for(let C=1;C<(1<<n)-1;C++){const d=H.reduce((s,[i,j,w])=>s+((((C>>i)^(C>>j))&1)?w:0),0);
 if(d<2*e+1)throw Error('cut');cuts++;}
}
console.log({cuts});
```
