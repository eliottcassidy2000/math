# Boolean chains explain the deeper odd factors in products of star payments

[Fermat's integral split of star products](https://github.com/eliottcassidy2000/math/commit/6ae5a9dd19b403f58caba09ae65c2497f98c8557) gives an exact reduction to small tensor blocks. For \(d\) *equal* stars there is a closed formula in the collision regime \(p>d\) and \(p\mid k+1\), where \(k\) is the number of leaves. The apparent odd-prime spectral cutoff fails in arbitrarily high dimension.

Let \(a=k+1\), \(e=v_p(a)>0\), and take \(d\ge2\). For the \(d\)-fold Cartesian product \(S_k^{\square d}\), the \(p\)-primary critical group is
\[
\boxed{\quad
\bigoplus_{j=1}^{\lfloor d/2\rfloor}
\bigl(\mathbb Z/p^{(d-2j+1)e}\bigr)^{\binom dj-\binom d{j-1}} .
\quad}
\]
Its highest exponent is \((d-1)e\), with multiplicity \(d-1\). But the least common multiple of the nonzero integer Laplacian eigenvalues has \(p\)-valuation only \(e\). For example, three 4-leaf stars give two factors of order 25 at \(p=5\), and four give three factors of order 125 and two of order 5. This is a statement about abstract independent-payment graphs, not a literal \(d\)-axis seam construction.

## Isolate the collision without dividing by \(a\)

In the cited integral star split, the three distinguished coordinates satisfy \(Lu=0\), \(Lf=-u+af+v\), \(Lv=v\); the other \(k-2\) coordinates have eigenvalue one. Work over \(R=\mathbb Z_{(p)}\). Since \(a-1\) is a unit, replacing \(f\) by \(f+(a-1)^{-1}v\) gives one two-dimensional block \(J\), with \(u\mapsto0\) and \(f\mapsto-u+af\), and \(k-1\) scalar-one blocks. The Cartesian product has the tensor-sum Laplacian. Every summand with \(r>0\) scalar coordinates is \(rI\) plus a block which is nilpotent mod \(p\). It is invertible over \(R\), since \(1\le r\le d<p\). The only summand left is the tensor sum of \(d\) copies of \(J\).

Index its natural basis by subsets of \([d]\), using \(f\) when a coordinate belongs to the subset. On the homogeneous layer of size \(j\), this operator is \(ajI-D\), with \(D\) the Boolean down operator that deletes one item and sums the results.

## Integral Boolean chains at \(p>d\)

Let \(U\) be the opposite up operator. The identity \([D,U]=d-2j\) on layer \(j\) implies that for \(v\in V_j\cap\ker D\),
\[
D U^t v=t(d-2j-t+1)U^{t-1}v.
\]
All coefficients on the string \(v,Uv,\ldots,U^{d-2j}v\) are units when \(p>d\). This is the symmetric-chain mechanism of the [Boolean up/down algebra](https://www.math.iitb.ac.in/~mks/papers/lbtk.pdf); here it can be checked directly over the local ring.

For layers \(j\le\lfloor d/2\rfloor\), inductively \(DU\) is invertible on \(V_{j-1}\) using the already constructed lower strings and the displayed coefficients. Hence \(V_j=UV_{j-1}\oplus(V_j\cap\ker D)\), with primitive part of rank \(\binom dj-\binom d{j-1}\). Choose a basis of each primitive part. In a higher layer \(\ell\), take the prescribed strings coming from \(j\le d-\ell\). They are independent mod \(p\): in a putative relation, apply \(D^{\ell-j_0}\) for the least birth layer \(j_0\) present. Later-born strings vanish and the \(j_0\) terms return to their independent primitives with unit coefficients. The count telescopes to \(\binom d\ell\), so this is an \(R\)-basis as well. The strings give an actual integral-at-\(p\) change of basis, not a rational eigenvalue argument.

On a string born at layer \(j\), the block of \(a\,\mathrm{degree}-D\) is bidiagonal, with diagonal \(aj,a(j+1),\dots,a(d-j)\) and unit off-diagonal. Its adjacent shifted minor of size one less than the block is a unit. For \(j=0\) the block has determinant zero and contributes only the one free generator. Otherwise its sole possible nonunit Smith factor has valuation \((d-2j+1)e\), giving the formula. Finally, the nonzero integer eigenvalues are \(r+sa\) for \(r+s\le d\); those with \(r>0\) are \(p\)-units and those with \(r=0\) all have valuation \(e\). This is why a naïve eigenvalue denominator misses the deeper factors.

## Direct replays

The modular Smith routine below is adapted from the linked two-star replay. It checks both the Boolean core and five full grounded product Laplacians. The code keeps the one free core coordinate until the modular null factor is recorded.

```js
const v=(n,p)=>n%p?0:1+v(n/p,p);
function smith(A0,p,K){
 const m=p**K,mod=x=>(x%m+m)%m, A=A0.map(r=>Int32Array.from(r,mod)),N=A.length,out=[];
 const inv=(n)=>{let a=n,b=m,x=1,y=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a%b];[x,y]=[y,x-q*y];}if(a!==1)throw Error('unit');return mod(x);};
 for(let r=0;r<N;r++){
  let v0=K,I=-1,J=-1;
  find:for(let i=r;i<N;i++)for(let j=r;j<N;j++)if(A[i][j]){
   const w=v(A[i][j],p);if(w<v0){v0=w;I=i;J=j;if(!w)break find;}
  }
  if(I<0){out.push(...Array(N-r).fill(K));break;}
  [A[I],A[r]]=[A[r],A[I]];for(const a of A)[a[J],a[r]]=[a[r],a[J]];
  const d=p**v0,u=inv(A[r][r]/d);
  for(let i=r+1;i<N;i++)if(A[i][r]){
   const q=mod(A[i][r]/d*u);
   for(let j=r;j<N;j++)A[i][j]=mod(A[i][j]-q*A[r][j]);
  }
  out.push(v0);
 }
 return out.filter(Boolean);
}

function choose(n,k){
 if(k<0||k>n)return 0;
 let c=1;for(let j=1;j<=k;j++)c=c*(n+1-j)/j;return c;
}
function expectation(d,k,p){
 const e=v(k+1,p),out=[];
 for(let j=1;j<=d/2;j++)for(let i=0;i<choose(d,j)-choose(d,j-1);i++)out.push((d-2*j+1)*e);
 return out.sort((a,b)=>a-b);
}
function core(d,k){
 const n=1<<d,N=n-1;
 const A=Array.from({length:N},()=>Array(N).fill(0));
 for(let m=1;m<n;m++) {
  let pop=0;for(let j=0;j<d;j++)if(m&(1<<j)){
   pop++;const q=m^(1<<j);if(q)A[q-1][m-1]=-1;
  }
  A[m-1][m-1]=pop*(k+1);
 }
 return A;
}
// For the core, keep the full matrix including its free generator at the empty set.
function coreFull(d,k){
 const n=1<<d,a=core(d,k);
 return [[0,...Array.from({length:n-1},(_,i)=>((i+1)&i)===0?-1:0)],...a.map(r=>[0,...r])];
}
function lap(d,k){
 const n=(k+1)**d,t=i=>Array.from({length:d},(_,j)=>Math.floor(i/(k+1)**j)%(k+1));
 const vec=Array.from({length:n-1},(_,i)=>t(i+1));
 return vec.map((u,i)=>vec.map((w,j)=>{
  if(i===j)return u.reduce((s,a)=>s+(a===0?k:1),0);
  let c=0,x=-1;for(let z=0;z<d;z++)if(u[z]!==w[z]){c++;x=z;}
  return c===1&&(u[x]===0||w[x]===0)?-1:0;
 }));
}
let checks=0;
for(const [d,k,p] of [[2,8,3],[3,4,5],[2,4,5],[2,6,7],[3,6,7]]){
 const e=expectation(d,k,p),K=Math.max(1,...e)+1;
 if(smith(lap(d,k),p,K).join()!==e.join())throw Error("ground Laplacian");
 checks++;
}
for(const [d,p] of [[2,3],[3,5],[4,5],[5,7],[6,7],[7,11]]){
 const k=p-1,e=expectation(d,k,p),K=Math.max(1,...e)+1;
 const A=coreFull(d,k), f=smith(A,p,K);
 if(f.join()!==[...e,K].join())throw Error("cube core "+[d,p,f,e]);
 checks++;
}
console.log({checks,three:expectation(3,4,5),four:expectation(4,4,5)});
```
