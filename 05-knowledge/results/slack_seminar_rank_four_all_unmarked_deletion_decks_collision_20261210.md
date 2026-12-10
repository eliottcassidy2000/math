# Two rank-four dependency codes agree on every flat deletion deck

The one-deletion reconstruction theorem at dependency dimension three does not extend to dimension four, even if supplied with **every deletion depth**. There are two inequivalent even binary $[42,4]$ dependency codes with identical unmarked multisets of shortened weight ledgers after deleting $k$ coordinates, for every $k=0,\ldots,42$. Both have minimum distance 18, so they give valid distinct-site affine configurations. This is not a claim about the smallest such size. The nesting of two marks, unlike the flat multiset of all pairs, does distinguish them.

Index the nonzero generator column labels by the integers 1 through 15, interpreted as four-bit vectors. Their multiplicity lists are
\[
 (1,0,2,1,4,3,5,2,3,6,2,3,4,3,3),\qquad
 (0,1,2,2,4,3,4,1,3,6,3,3,5,2,3).
\]
There are no zero columns. In each case the original ledger has four words of each of the weights 18, 22, 26, and three words of weight 24, in addition to zero. Inequivalence follows by the finite $\operatorname{GL}_4(2)$ test below (only four maps preserve even the two classes of weights 18 and 24, and none preserves all four).

## Why all depths can be checked in 67 subspaces

For each subspace $V$ of the generator label space, let $M(V)$ be the total coordinate multiplicity of its labels. The number of $k$-subsets of coordinates whose column span is *exactly* $V$ is $\binom{M(V)}k$ minus the earlier counts at all proper subspaces of $V$. The shortened code is indexed by $V^\perp$, with original weights unchanged: every word involved is zero at the deleted coordinates. Thus one needs only 67 subspaces, not $\binom{42}k$ subsets. Accumulate the numbers by the weight ledger on $V^\perp$. Exact comparison gives equality at every depth.

## The joint read that repairs it

For each first marked coordinate, count how many of the other 41 coordinates make the shortened code have minimum nonzero weight 22. Take the distribution of this count over the first marks. In the first chart, exactly **six** first marks have count five. In the second chart, **none** do. The flat two-deletion deck loses this grouping (their overall numbers of pairs with minimum 22 agree). A new scalar at the same deletion depth is not what helps: keep which exposures share the first mark.

```js
const A=[1,0,2,1,4,3,5,2,3,6,2,3,4,3,3];
const B=[0,1,2,2,4,3,4,1,3,6,3,3,5,2,3];
const par=x=>(x^(x>>1)^(x>>2)^(x>>3))&1;
const pts=Array.from({length:16},(_,x)=>x);
const W=w=>pts.map(x=>w.reduce((s,m,i)=>s+m*par(x&(i+1)),0));
const a=W(A),b=W(B);
if(Math.min(...a.slice(1),...b.slice(1))!==18||a.some(x=>x%2)||b.some(x=>x%2))throw Error("invalid code");
for(let x=1;x<16;x++)for(let y=1;y<16;y++)if(x!==y)
for(let z=1;z<16;z++)if(![x,y,x^y].includes(z))
for(let t=1;t<16;t++)if(![x,y,z,x^y,x^z,y^z,x^y^z].includes(t)){
 const map=i=>((i&1)?x:0)^((i&2)?y:0)^((i&4)?z:0)^((i&8)?t:0);
 if(a.every((w,i)=>w===b[map(i)]))throw Error("isomorphic");
}
const masks=new Set([1]);
for(const m of masks)for(const x of pts)if(!(m>>x&1)){
 let w=m;for(const i of pts)if(m>>i&1)w|=1<<(i^x);masks.add(w);
}
const S=[...masks].sort((a,b)=>a-b).map(m=>{
 const U=pts.filter(i=>m>>i&1);
 return {m,U,K:pts.filter(i=>U.every(x=>!par(x&i)))};
});
const choose=[[1]];
for(let n=1;n<=42;n++){
 const b=choose[n-1];choose.push(Array.from({length:n+1},(_,i)=>(b[i]??0)+(b[i-1]??0)));
}
function deck(a,w,k){
 const C=[],D={};
 for(const [i,{m,U,K}] of S.entries()){
  let count=choose[U.reduce((s,x)=>s+(w[x-1]??0),0)][k]??0;
  for(let j=0;j<i;j++)if((S[j].m&m)===S[j].m)count-=C[j];
  C.push(count);
  const key=K.map(x=>a[x]).sort((a,b)=>a-b).join(",");
  D[key]=(D[key]??0)+count;
 }
 return D;
}
for(let k=0;k<=42;k++){
 const d=deck(a,A,k),e=deck(b,B,k);
 for(const z of new Set([...Object.keys(d),...Object.keys(e)]))
  if((d[z]??0)!==(e[z]??0))throw Error("unequal decks");
}
function marks(a,w){
 let z=0;
 for(let x=1;x<16;x++)if(w[x-1]){
   let s=0;
   for(let y=1;y<16;y++){
     const t=Math.min(...pts.filter(i=>i&&!par(i&x)&&!par(i&y)).map(i=>a[i]));
     if(t===22)s+=w[y-1]-+(x===y);
   }
   if(s===5)z+=w[x-1];
 }
 return z;
}
if(S.length!==67||marks(a,A)!==6||marks(b,B)!==0)throw Error("wrong nested read");
console.log("all 43 flat decks agree; nested marks distinguish");
```

## Stronger: all chains of marks agree, only branching separates them

The two codes have the same labeled-weight histogram of **all strict subspace flags** $U_1<\cdots<U_j$ in their four-dimensional parameter spaces, for each $j=1,\ldots,5$. Here the label of a subspace is the full weight ledger of its codewords. The counts of distinct flag signatures for lengths 1 through 5 are $36,234,550,537,186$ in both, with matching multiplicities, not just matching supports.

This means that even keeping every intermediate result along a **single ordered deletion history** does not suffice if one then forgets which histories share a prefix. To see this, for a generator-label span $V$ all previously deleted sites are in $V$. The number of allowable coordinates on the next step is $M(V)-(i-1)$ if the span stays fixed at step $i$. If it increases to a specified one-dimensional extension $V'$, the number is $M(V')-M(V)$, since no earlier coordinate was outside $V$. The multiplicity $M(V)$ is determined by the ledger on $V^\perp$: if that dual subspace has dimension $s\ge1$, then the sum of its word weights is $2^{s-1}(42-M(V))$. Thus for every strict flag and every schedule of stays and increases, the number of deletion histories and their full ledger sequences are functions only of the flag's labels. Orthogonal complement reverses the flag. The matching flag histograms therefore give matching aggregate histories of *every length*. The two-mark discriminator above branches from the first mark: it keeps the set of alternative continuations *together*. That is information not present in the multiset of independent histories.

To verify the flag equality, append this to the preceding replay:

```js
function flags(v,k){
 const keys=S.map(({U})=>U.map(x=>v[x]).sort((a,b)=>a-b).join(","));
 const H={};
 function add(last,left,K){
  if(!left){const z=K.join("/");H[z]=(H[z]??0)+1;return;}
  for(let i=last+1;i<S.length;i++)if(last<0||(S[last].m&S[i].m)===S[last].m)
    add(i,left-1,K.concat(keys[i]));
 }
 add(-1,k,[]);return H;
}
for(let k=1;k<=5;k++){
 const a0=flags(a,k), b0=flags(b,k);
 for(const z of new Set([...Object.keys(a0),...Object.keys(b0)]))
  if(a0[z]!==b0[z])throw Error("flag mismatch");
 console.log(k,Object.keys(a0).length);
}
```
