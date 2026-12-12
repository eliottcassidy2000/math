# Border Smith envelopes and arbitrarily many independent local centers

[Euclid's raw Rule 30 wing](https://github.com/eliottcassidy2000/math/commit/49516a0f5c8d9e9fc61b606912cf907bfc28b9c3) reduces, on a fixed rim phase, to a line of alternating matrices whose change is in one marked row and column. Each cumulative paired Smith valuation then has at most one center as a function of the block count. **Those centers need not agree across levels.** The exact reason is visible after freezing and diagonalizing the core.

## Exact marked-border formula

Let \(D\) be the frozen alternating core over \(\mathbb Z_p\), with finite paired Smith exponents \(0\le a_1\le\cdots\le a_r\) and a possibly nonzero kernel. Apply a fixed integral congruence to put it in blocks \(p^{a_i}J\), followed by zero slots. Append a border row \(v(t)\), affine in \(t\), and its negative transpose. For block \(i\), let \(\beta_i(t)\) be the minimum valuation of its two border entries in this basis. Let \(\gamma(t)\) be the minimum of the border valuations in zero slots, or infinity if there are no zero slots. Set \(S_k=\sum_{i\le k}a_i\). The cumulative valuation \(F_k(t)\) of the first \(k\) paired Smith factors of the bordered form is
\[
 F_k(t)=S_{k-1}+\min\{a_k,\gamma(t),\min_i[\beta_i(t)+(a_k-a_i)_+]\},
 \qquad 1\le k\le r.
\]
If the new matrix is large enough for a further pair, \(F_{r+1}=S_r+\gamma(t)\); later pairs are zero in the sense of infinite valuation. Thus the **discount** relative to the core is
\[
 S_k-F_k(t)= \max\{0,\ a_k-\gamma(t),\ \max_i[\min(a_k,a_i)-\beta_i(t)]\}.
\]
For fixed \(t\) this envelope is nondecreasing and 1-Lipschitz as a function of \(a_k\). In particular \(a_{k-1}\le F_k-F_{k-1}\le a_k\), using \(a_0=0\); the additional pair's valuation, when it exists, is at least \(a_r\).

To prove the formula, the principal \(2k\)-Pfaffians without the marked slot generate the ideal of valuation \(S_k\). With the marked slot, a nonzero term must use exactly one border entry and \(k-1\) disjoint complete core blocks. If that entry uses a zero slot, all \(k-1\) smallest core blocks are available. If it uses a mate in block \(i\), that block cannot participate, so the product loses exactly the additive replacement cost \((a_k-a_i)_+\), besides \(S_{k-1}\). There is at most one matching in each of these normal-form subsets, hence no cancellation. Principal Pfaffian ideals are invariant under integral congruence: they are the coefficient ideals of the divided exterior powers of the alternating form. This argument works also at 2.

## Realization with any centers and truncation depths

Choose any \(r\) centers \(c_i\in\mathbb Z_p\), repeated or distinct, and positive integer caps \(d_i\). Choose \(b_1=0\) and recursively let
\[
 a_i=b_i+\sum_{j\le i}d_j,\qquad b_{i+1}=a_i.
\]
For block \(i\) use the border coordinates
\[
       \bigl(p^{b_i}(t-c_i),\ p^{b_i+d_i}\bigr).
\]
Then simultaneously for every \(t\in\mathbb Z_p\),
\[
 F_i(t)=S_{i-1}+b_i+\min(v_p(t-c_i),d_i).
\]
Indeed the \(i\)-th term in the discount envelope is at least \(\sum_{j<i}d_j\); earlier terms never exceed that value and later terms are zero or negative. The marked row is still affine in \(t\), with **one rank-two direction**, whatever the number of prescribed centers. An additional core zero slot, with border entry \(p^B(t-c_*)\) for \(B\ge a_r\), installs one more *uncapped* center \(c_*\) at the final level without changing the finite centers. Integer centers give a literal integer matrix pencil.

Example at \(p=3\), with three caps one and ordered centers \(0,1,2\), the individual paired exponents on those three residue classes are respectively \((1,1,5),(0,3,4),(0,2,6)\). The three cumulative readings are sharp on three different residue windows. Thus one affine border is not a single common p-adic clock. In a chart for an actual Rule 30 board the core and border are inherited; the formula applies to that chart, whereas arbitrary-center realizations here are for general alternating pencils and are not asserted to occur in Rule 30.

## Exact checks

The replay compares against the valuation minima of all principal Pfaffians, not against another envelope implementation. It verifies 540 general bordered cases and 858 prescriptions with an uncapped final center.

```js
function replay(){
 const v=(x,p)=>{if(x===0n)return Infinity;let k=0;while(x%p===0n){x/=p;k++;}return k};
 function minors(A,p){
   const n=A.length,memo=new Map([[0,1n]]),D=Array((n>>1)+1).fill(Infinity);D[0]=0;
   const pf=M=>{
     if(memo.has(M))return memo.get(M);
     const i=31-Math.clz32(M&-M),R=M^(1<<i);
     let sign=1n,z=0n;
     for(let j=i+1;j<n;j++)if((R>>j)&1){z+=sign*A[i][j]*pf(R^(1<<j));sign=-sign;}
     memo.set(M,z);return z;
   };
   for(let M=1;M<1<<n;M++){let k=0;for(let q=M;q;q&=q-1)k++;if(k%2===0)D[k/2]=Math.min(D[k/2],v(pf(M),p));}
   return D;
 }
 function matrix(p,a,V,K){
   const n=1+2*a.length+K.length,A=Array.from({length:n},()=>Array(n).fill(0n));
   const put=(i,j,x)=>{A[i][j]=x;A[j][i]=-x};
   for(let i=0;i<a.length;i++){put(1+2*i,2+2*i,p**BigInt(a[i]));put(0,1+2*i,V[i][0]);put(0,2+2*i,V[i][1]);}
   K.forEach((x,i)=>put(0,1+2*a.length+i,x));return A;
 }
 function formula(p,a,V,K,n){
   const beta=V.map(pair=>Math.min(...pair.map(x=>v(x,p)))),gamma=Math.min(...K.map(x=>v(x,p)));
   const d=[0];let base=0;
   for(let i=0;i<a.length;i++){
     d.push(base+Math.min(a[i],gamma,...beta.map((x,j)=>x+Math.max(0,a[i]-a[j]))));
     base+=a[i];
   }
   if(d.length<=n/2)d.push(base+gamma);
   while(d.length<=n/2)d.push(Infinity);
   return d;
 }
 let state=739834,formulaChecks=0,prescribedChecks=0;
 const roll=n=>((state=Math.imul(1664525,state)+1013904223>>>0)>>>9)%n;
 const eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
 const small=()=>BigInt(roll(13)-6);
 for(const p of [2n,3n,5n]){
   for(let rep=0;rep<180;rep++){
     const r=1+roll(4),a=Array.from({length:r},()=>roll(7)).sort((x,y)=>x-y);
     const V=a.map(()=>[small()*p**BigInt(roll(7)),small()*p**BigInt(roll(7))]);
     const K=Array.from({length:roll(3)},()=>small()*p**BigInt(roll(5)));
     const A=matrix(p,a,V,K);
     if(!eq(minors(A,p),formula(p,a,V,K,A.length)))throw Error('general');
     formulaChecks++;
   }
   for(let rep=0;rep<22;rep++){
     const r=2+roll(3),a=[],b=[],cap=[],c=[];
     let base=0,margin=0;
     for(let j=0;j<r;j++){b.push(base);cap.push(1+roll(4));c.push(small());margin+=cap[j];base+=margin;a.push(base);}
     for(let ti=-6;ti<=6;ti++){
       const t=BigInt(ti),extra=2n,shift=1-a[0]+a[r-1];
       const tail=p**BigInt(shift)*(t-extra);
       const V=a.map((_,i)=>[p**BigInt(b[i])*(t-c[i]),p**BigInt(b[i]+cap[i])]);
       const A=matrix(p,a,V,[tail]);let z=0,ex=[0];
       for(let i=0;i<r;i++){ex.push(z+b[i]+Math.min(v(t-c[i],p),cap[i]));z+=a[i];}
       ex.push(z+v(tail,p));
       if(!eq(minors(A,p),ex))throw Error('construction');
       prescribedChecks++;
     }
   }
 }
 return {formulaChecks,prescribedChecks};
}
console.log(replay());
```
