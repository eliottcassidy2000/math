# Logarithmic cyclic Smith fixtures with both row and column load three

In [Hardy's binary Horner realization](https://github.com/eliottcassidy2000/math/blob/c857402a7877dce90d128c472a774bef13ff7b3a/research/hardy-boolean-cube-cyclic-smith-logarithmic-construction.md) the bit-one equation can have load four. Put $s=(1b_1\cdots b_k)_2$, $k\ge1$. A Boolean relation matrix presenting the cyclic group of order $s$ exists with:

- **Row load at most three**, in order $1+3k+b_1$ (never worse than the original size).
- **Both row and column load at most three**, in order $1+3k+2w$, where $w$ counts the ones among $b_1,\dots,b_k$.

Here “load” counts nonzero entries in a row or column. Adding a common origin realizes the square relation matrix as the difference rows of an affine Boolean bank; the extra affine column is not included in the load count. For odd $s$ the bank has full binary rank.

**Row-three construction.** Begin with a generator $t$ and let $z_0=t$. For each next bit introduce $a_i,d_i,z_i$ and impose
$$a_i+z_{i-1}=0,\quad d_i+z_{i-1}+b_i c=0,\quad z_i+a_i+d_i=0.$$
If the first next bit is zero, use $c=t$ throughout; no later $z_{i-1}$ is that same named variable. If the first bit is one, add a distinct $c$ with relation $c+a_1=0$, so $c=t$ but every matrix coefficient stays 0 or 1. The bit is now in a different row from one of the two negative copies of $z_{i-1}$, avoiding the four-term relation. Finish with $z_k=0$.

**Also bound the column load.** Start with a current reference $c_0=t$. At each bit one, introduce $n_j,c_j$ and impose $c_{j-1}+n_j=0$ and $n_j+c_j=0$. Use the newly allocated $c_j$ in that step's three-term row, and use it as the current reference for the next copying step. A copied $c_j$ has one defining occurrence, one use for its bit and at most one outgoing copy. The original $t$ occurs at most twice as $z_0$ and once as the seed of the copy chain. Every other named variable appears at most three times by inspection.

**Full Smith conclusion.** These are unit-pivot eliminations: first eliminate the reference chain or the single copied generator; then the two negative copies in each step and the new output. Each step becomes $z_i=2z_{i-1}+b_i t$. The last relation is exactly $st=0$. Thus all but the final Smith entry are units and the last is $s$, not just a determinant multiple. The replay additionally checks integer determinants and load limits in 1,024 instances. This is an integral presentation theorem, not Frobenius gluing.

```js
function make(s, both){
 const bits=s.toString(2).slice(1), names=["t"], rows=[], row=(...v)=>rows.push(v), put=(v)=>(names.push(v),v);
 let p="t", c="t";
 for(let j=0;j<bits.length;j++){
  const a=put("a"+j), b=put("b"+j), z=put("z"+j);
  row(a,p);
  if(bits[j]==="1"&&both){const n=put("n"+j),u=put("c"+j);row(c,n);row(n,u);c=u;}
  if(bits[j]==="1"&&!both&&j===0){c=put("c");row(c,a);}
  if(bits[j]==="1")row(b,p,c);else row(b,p);
  row(z,a,b);p=z;
 }
 row(p);
 if(rows.length!==names.length||rows.some(r=>r.length>3||new Set(r).size!==r.length)||
    both&&names.some(v=>rows.filter(r=>r.includes(v)).length>3))throw Error([s,both]);
 const k=bits.length,w=[...bits].filter(x=>x==="1").length;
 if(names.length!==1+3*k+(both?2*w:Number(bits[0]==="1")))throw Error("size");
 return rows.map(r=>names.map(v=>BigInt(r.includes(v))));
}
function determinant(A){
 let sign=1n,p=1n;
 for(let i=0;i<A.length-1;i++){
  let j=i;while(j<A.length&&!A[j][i])j++;if(j===A.length)return 0n;
  if(j!==i){[A[j],A[i]]=[A[i],A[j]];sign=-sign;}
  const q=A[i][i];
  for(let j=i+1;j<A.length;j++){
   for(let k=i+1;k<A.length;k++){const z=A[j][k]*q-A[j][i]*A[i][k];if(z%p)throw Error("division");A[j][k]=z/p;}
   A[j][i]=0n;
  }p=q;
 }return sign*A.at(-1).at(-1);
}
for(let s=2;s<=513;s++)for(const both of [false,true]){
 const a=determinant(make(s,both));if(a!==BigInt(s)&&a!==-BigInt(s))throw Error([s,both]);
}
```
