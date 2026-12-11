# One exact loaded read recovers the visible tournament seam

The [four-setting load test](https://app.slack.com/archives/C0CR5PHT4LR/p1797031670411409) extracts a mixed coefficient to detect reversal through two fixed child-drive patterns, regardless of the tournaments inside the children. With a tradeoff in load size and read precision, **one exact loaded \(z^{-4}\) read recovers every visible seam arrow at once**. This is a radix certificate, not a noise-robust or small-load scheme.

Let \(A\) be the adjacency matrix of a tournament obtained by substituting \(m\) child tournaments of sizes \(n_i\) into a seam tournament \(B\). The total number of vertices is \(N\). Fix integer child-drive vectors \(u,v\) and lift them to constant values \(\bar u,\bar v\) on each child. Child \(i\) receives uniform diagonal load \(\ell_i\). The observable is the skew coefficient of order \(z^{-4}\) in the compressed resolvent, namely
\[
 F(\ell)=\bar u^\mathsf{T}\bigl((A+L)^3-((A+L)^3)^\mathsf{T}\bigr)\bar v.
\]
For \(i<j\), say the seam edge is visible when \(w_{ij}=u_i v_j-u_j v_i\ne0\).

## Separate the unknown nuisance coefficients by address

The pure cubic term \(L^3\) is diagonal and has zero skew, so \(F\) has degree at most two in the loads. The only word in its noncommutative expansion contributing to \([\ell_i\ell_j]\), \(i\ne j\), is \(LAL\); adjacent load factors cannot select two different child blocks. Hence
\[
 [\ell_i\ell_j]F=n_i n_j\, w_{ij}(B_{ij}-B_{ji}).
\]
All constant, linear, and pure-square coefficients can be left unknown. Every coefficient is an integer of modulus at most \(M=16N^4\|u\|_\infty\|v\|_\infty\): expand the eight words, bound each skew endpoint factor by twice the drive product, and bound the number of four-index walks per word by \(N^4\).

Choose an odd prime \(p\ge m\), index children from zero, and set
\[
 b_i=2pi+(i^2\bmod p),\qquad K=1+\max_i b_i,\qquad R=2M+1.
\]
The \(b_i\) have distinct unordered pair sums, **including** repeats. Indeed their low parts sum to less than \(2p\); equality of two addresses gives equal index sums as integers, and then equal square sums modulo \(p\). As 2 is invertible this gives equal index products modulo \(p\), hence the same unordered pair of indices in \(\{0,\ldots,m-1\}\).

Use the single nonnegative load setting \(\ell_i=R^{K+b_i}\). The constant digit is at address zero; all linear digits lie below \(2K\). Every quadratic monomial has its own address \(2K+b_i+b_j\). In the balanced radix-\(R\) expansion of the one exact integer read, the corresponding digit is the coefficient of that monomial, since all digits lie in \([-M,M]\). Read an address for each visible edge and divide by its known nonzero factor. There is no use of a model for the internal child arcs. If the integer drive vectors are linearly independent at least one edge is visible, so the same setting detects complete seam reversal. Taking \(u_i=1,v_i=i\) makes every edge visible. A prime of order \(m\) gives a read and maximum load with \(O(m^2\log(2+N\|u\|_\infty\|v\|_\infty))\) bits. This does not claim that all those bits are necessary, or that an invisible edge cannot appear indirectly in another coefficient.

## Exact replay

The test varies seam arrows, internal arrows, child sizes and drives. It computes just the one loaded cubic skew, then decodes in balanced radix with no input about internal arcs. Expected: 108 tournaments and 1,625 recovered visible edges.

~~~js
function recover(A,child,u,v){
 const n=A.length,m=u.length,U=Math.max(...u.map(Math.abs)),V=Math.max(...v.map(Math.abs));
 const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(q=>p%q);
 let p=Math.max(3,m);while(!prime(p))p++;
 const b=u.map((_,i)=>2*p*i+i*i%p),K=Math.max(...b)+1;
 const M=16n*BigInt(n)**4n*BigInt(U)*BigInt(V),R=2n*M+1n;
 const loads=b.map(e=>R**BigInt(K+e));
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
 const cv=v=>child.map(i=>BigInt(v[i]));
 const step=z=>A.map((row,i)=>dot(row.map(BigInt),z)+loads[child[i]]*z[i]);
 const cube=z=>step(step(step(z)));
 let F=dot(cv(u),cube(cv(v)))-dot(cv(v),cube(cv(u)));
 const digits=[];
 while(F){
  let d=(F%R+R)%R;if(d>M)d-=R;
  digits.push(d);F=(F-d)/R;
 }
 const T=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  const h=2*K+b[i]+b[j],w=u[i]*v[j]-u[j]*v[i];
  if(w)T.push([i,j,(digits[h]??0n)/(BigInt(w)*BigInt(child.filter(a=>a===i).length)*BigInt(child.filter(a=>a===j).length))]);
 }
 return T;
}
let seed=9623;
const rng=q=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%q;};
let edges=0,graphs=0;
for(let m=2;m<=10;m++)for(let it=0;it<12;it++){
 const child=Array.from({length:m},(_,i)=>Array(rng(3)+1).fill(i)).flat();
 const u=Array.from({length:m},()=>rng(5)-2),v=Array.from({length:m},()=>rng(5)-2);
 if(!u.some(Boolean)||!v.some(Boolean))continue;
 const n=child.length;
 const Q=Array.from({length:m},()=>Array(m).fill(0)),A=Array.from({length:n},()=>Array(n).fill(0));
 const set=(A,i,j)=>{A[i][j]=rng(2);A[j][i]=1-A[i][j]};
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)set(Q,i,j);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  if(child[i]===child[j])set(A,i,j);
  else{A[i][j]=Q[child[i]][child[j]];A[j][i]=1-A[i][j];}
 }
 for(const [i,j,bit] of recover(A,child,u,v)){if(bit!==BigInt(Q[i][j]-Q[j][i]))throw Error("decode");edges++;}
 graphs++;
}
console.log([graphs,edges]);
~~~
