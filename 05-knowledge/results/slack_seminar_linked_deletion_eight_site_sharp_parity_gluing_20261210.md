# Eight sites per block are sharp for equal-coset parity gluing

[Hadamard's parity gluing](slack_seminar_linked_deletion_exact_unbounded_blind_depth_20261210.md) and [Shannon's nine-site block](slack_seminar_linked_deletion_nine_site_chiral_blocks_20261210.md) isolate each block in the hypergraph of weight-four words. Allowing some of those words to bridge blocks makes eight sites sufficient: the bridges themselves give the anchors, and a specific weight-six ledger recovers what remains. An exhaustive small-block classification proves that eight is sharp for this model, even if no assumptions about connectedness or the inactive coset's minimum are imposed.

## Eight-site block and blindness

On bit positions \(0,\ldots,7\), use integer masks
\[
 H=\{0,15,243,252\},\qquad U=17+H,\quad V=48+H,\quad W=33+H
\]
with XOR addition. This is a valid even local subcode of dimension two and minimum weight four. The three nontrivial cosets have the common enumerator \(z^2+2z^4+z^6\). The single-site shortening ledgers of \(U,V\) differ as multisets (the ledger \(2z^4\) occurs once for \(U\), twice for \(V\)); hence no coordinate permutation can exchange them. On deleting site \(0\) the difference \(P_U-P_V\) is \(z^4-z^2\).

For \(r\ge3\), assemble \(r\) blocks, taking a common branch bit \(t\), and in each block take the second bit selecting one of \(H,W\) when \(t=0\), or \(U,V\) when \(t=1\). Constrain second-bit parity to \(\epsilon t\). The two resulting linear codes \(D_\epsilon\) have length \(8r\), dimension \(3r\), are even, and have minimum weight four: in the inactive branch nonzero \(W\) occurs at least twice and in the active branch each block has weight at least two. Across all weight classes the linked difference factors as the product of the \(r\) active-coset differences after the marks in each block. It vanishes through \(r-1\) marks, and marking site \(0\) in each block gives \((z^4-z^2)^r\).

## Recovering the blocks even with bridges

Classify sites by degree in the 4-uniform hypergraph of weight-four word supports. In each block the four types have coordinates
\[
 A=\{0\},\quad B=\{1,2,3\},\quad C=\{5\},\quad D=\{4,6,7\},
\]
with degrees \(r,1,r-1,0\), respectively. These are distinct for all \(r\ge3\). This follows because the only weight-four words are \(15\) in a single block and the two-block unions of the minimum word \(33\) of \(W\). The local 4-edge containing an \(A\) and three \(B\)'s recovers its three \(B\)'s. Intersect the \(C\)-sites in all bridging 4-edges through that \(A\): the common \(C\) is its own, since there are at least two other blocks.

In the weight-six ledger, keep only supports with **no \(A\) and exactly one \(C\)**. In the inactive branch, any contribution from \(W\) must involve at least two \(W\)'s, so a weight-six such word would include at least one minimum \(W\) word and therefore an \(A\). The retained inactive words are exactly local masks \(252\), each comprising its \(C\), two \(B\)'s and all three \(D\)'s. The active branch cannot contribute unless \(r=3\); then all three blocks must be minimum words, and no \(A\) forces all three words to belong to \(V\), giving three \(C\)'s, not one. Thus the weight-six ledger recovers the remaining sites block by block.

Any coordinate equivalence now permutes the blocks. Inside a recovered block, words supported in that block give \(H\). Words supported in at most two blocks give the inactive projection \(H\cup W\), so \(W\) is intrinsic too. The other two cosets cannot be exchanged because their single-site shortening inventories differ. Hence the global bit parity cannot change: \(D_0,D_1\) are inequivalent as affine configurations, not just on fixed names.

## Exact lower bound for this block model

For \(n\le7\) enumerate every even binary subcode \(H\) of distance at least four (allow the zero code), then enumerate all unordered pairs of distinct nonzero even \(H\)-cosets \(U,V\) with equal ordinary weight enumerators. The counts of pairs at \(n=1,\ldots,7\) are
\[
 0,\ 0,\ 3,\ 18,\ 100,\ 1050,\ 13426.
\]
In every pair an involutive permutation preserves \(H\) and exchanges \(U,V\), which also fixes \(W=U+V\). Acting in any one block exchanges the parities, so these models cannot give an inequivalent pair. The enumeration does not require the weight-four supports to cover or connect the sites. At eight the pair displayed above is not exchangeable. The lower bound is for the even equal-coset block mechanism, not a bound on the length of arbitrary non-block depth-\(r\) collisions.

The replay constructs the subspaces by adjoining all allowed even words, discarding any span containing weight two, and deduplicates full word lists. This cannot omit an eligible subspace: every member of any basis is an allowed word and every intermediate span lies in the target subspace. The permutation routine enumerates all partitions of the named sites into singletons and transpositions. Thus each small positive exchange is witnessed by a literal site involution, not by a spectral heuristic.

### Replay

```js

function cert(n){
 const N=1<<n,wt=Array.from({length:N},(_,i)=>{let w=0;for(;i;i&=i-1)w++;return w;});
 const ev=wt.map((w,i)=>w%2===0?i:-1).filter(x=>x>=0),good=ev.filter(x=>wt[x]>=4);
 const invol=[];
 function match(a,used){
   if(used===N-1){
     const p=[0];for(let x=1;x<N;x++){const b=x&-x;p[x]=p[x^b]|(1<<a[Math.log2(b)]);}
     invol.push(p);return;
   }
   let i=0;while(used>>i&1)i++;
   a[i]=i;match(a,used|1<<i);
   for(let j=i+1;j<n;j++)if(!(used>>j&1)){a[i]=j;a[j]=i;match(a,used|1<<i|1<<j);}
 }
 match([],0);
 let layer=new Map([["0",[0]]]),count=0;
 while(layer.size){
   const next=new Map();
   for(const H of layer.values()){
     const has=new Set(H);
     for(const x of good)if(!has.has(x)){
       const ext=H.map(h=>h^x);
       if(ext.every(y=>wt[y]>=4)){const G=H.concat(ext).sort((a,b)=>a-b);next.set(G.join(),G);}
     }
     const seen=new Set(H), buckets=new Map();
     let aut=null;
     for(const x of ev)if(!seen.has(x)){
       const W=H.map(h=>h^x);
       W.forEach(y=>seen.add(y));
       const a=Array(n+1).fill(0);W.forEach(y=>a[wt[y]]++);
       const key=a.join(),same=buckets.get(key)??[];
       if(same.length)aut??=invol.filter(p=>H.every(h=>has.has(p[h])));
       for(const y of same){
         count++;
         if(!aut.some(p=>has.has(p[x]^y)))throw Error('unexchanged cosets');
       }
       same.push(x);buckets.set(key,same);
     }
   }
   layer=next;
 }
 return count;
}
for(const [i,want] of [0,0,3,18,100,1050,13426].entries())
 if(cert(i+1)!==want)throw Error('wrong finite census');
const pc=x=>{let s=0;for(;x;x&=x-1n)s++;return s;};
const H=[0,15,243,252],U=17,V=48,W=33;
for(let r=3;r<=5;r++)for(let e=0;e<2;e++){
 let small=[[],[],[],[],[],[],[]];
 const rec=(i,b,p,x)=>{
  if(i===r){if(p===e*b&&pc(x)<=6)small[pc(x)].push(x);return;}
  const reps=b?[U,V]:[0,W];
  for(const [a,L] of reps.entries())for(const w of H)rec(i+1,b,p^a,x|(BigInt(w^L)<<BigInt(8*i)));
 };
 for(let b=0;b<2;b++)rec(0,b,0,0n);
 if(small[1].length||small[2].length||small[3].length||small[5].length)throw Error('distance or parity');
 const D=Array.from({length:r*8},(_,i)=>small[4].filter(w=>w>>BigInt(i)&1n).length);
 for(let j=0;j<r;j++){
  if(D.slice(j*8,8*j+8).join()!==[r,1,1,1,0,r-1,0,0].join())throw Error('degrees');
  const bit=i=>1n<<BigInt(8*j+i),at=A=>A.reduce((u,i)=>u|bit(i),0n);
  const h=small[4].find(x=>(x&bit(0))&&pc(x&mask(D,d=>d===1))===3);
  const cs=small[4].filter(x=>(x&bit(0))&&pc(x&mask(D,d=>d===r))===2)
    .reduce((x,y)=>x&y,mask(D,d=>d===r-1));
  const r6=small[6].filter(x=>(x&cs)&&!(x&mask(D,d=>d===r))&&pc(x&mask(D,d=>d===r-1))===1);
  if(cs!==bit(5)||h!==at([0,1,2,3])||r6.length!==1||r6[0]!==at([2,3,4,5,6,7]))throw Error('wrong intrinsic block');
 }
}
function mask(D,f){return D.reduce((x,d,i)=>f(d)?x|(1n<<BigInt(i)):x,0n);}

```
