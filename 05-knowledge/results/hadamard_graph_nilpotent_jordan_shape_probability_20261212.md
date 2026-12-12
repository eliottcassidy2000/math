# Exact Jordan-shape law of nilpotent graph adjacencies mod two

In contrast with the [total at a prescribed power bound](https://github.com/eliottcassidy2000/math/commit/70ca4aaa6be845e84a78de235914239b4884c263), the following counts each individual Jordan type. No marked symplectic reduction is needed: vary the symmetric form along with the operator, then fix it back to the dot product.

For a nilpotent shape with m_j blocks of size j, set n=sum j*m_j, c_i=sum_(j>=i)m_j, H=sum c_i^2, o=sum_(j odd)m_j, and P_k=product_(i=1..k)(1-4^(-i)). If some even size has odd multiplicity, the probability under a uniform labeled graph is zero. Otherwise it is exactly
```
P_floor((n-1)/2) / product_j P_floor(m_j/2)
  * ( 2^(-(H-o)/2) - [all m_j even] 2^(-(H+n)/2) ).
```

## Count the form, then count the actual graphs

Fix an abstract Jordan shift A and vary nonsingular symmetric matrices B such that BA is alternating. If the individual chain lengths are l_i, put L=sum_(i<h) min(l_i,l_h), E=sum_i ceil(l_i/2)=(n+o)/2. The cross-moments B(x_i,A^k x_h) on different generators are free up to min(l_i,l_h), while the self-moments vanish for odd k and are free for even k. Thus the space of forms has dimension L+E. Nonsingularity is exactly invertibility of each top equal-length moment matrix: compare with the form given by reversal on each chain, and use the block-triangular quotient map on the module modulo A. Its diagonal blocks are those primitive moment matrices; invertibility there lifts through the nilpotent filtration. At length j the top moment is at k=j-1, so it is alternating for even j and symmetric for odd j.

Write G_m=product_(i=1..m)(1-2^(-i)). The invertible fraction of alternating m-by-m forms (even m) is G_m/P_(m/2), by the GL/Sp orbit count. For all symmetric m-by-m forms the corresponding fraction is G_m/P_floor(m/2). Indeed the nonalternating forms constitute the GL orbit of the dot product, and in even m add the alternating orbit. At m=2t their respective factors after G_m are 1/P_(t-1) and 2^(-2t)/P_t, summing to 1/P_t. Thus the product of these fractions times 2^(L+E) counts all nonsingular B in question. To keep only those congruent to the graph's dot product, subtract the alternating B; that makes every self-moment zero, leaving dimension L, and imposes alternating primitive forms at every length.

The centralizer of the abstract A in GL has order 2^H product_j G_(m_j): the module endomorphism dimension is H=n+2L and each equal-length diagonal block on the quotient must be invertible. The dot product has stabilizer of order 2^binom(n,2) P_floor((n-1)/2). For odd n split off the norm-one all-ones vector and take the symplectic stabilizer of the complement. For even n that vector is isotropic; choose its dual in 2^(n-1) ways and then choose a symplectic basis change in the orthogonal complement of the marked plane. Now double count pairs (A,B) with A in the specified GL class and B congruent to the dot product. Dividing by the orbit size for B fixes the original basis. The G_(m_j) factors cancel, and L+E-H=-(H-o)/2 and L-H=-(H+n)/2 give exactly the formula.

## Every fixed power and its shape fluctuations

At fixed cutoff d, write n=2dh+rho and c_i=2h+x_i for i=1..d. The x_i decrease weakly and sum to rho; the even-length constraints become fixed parities on their differences. The square sum differs from n^2/d by sum x_i^2-rho^2/d. If d is even, o uses only differences in x; if d is odd, o also includes c_d, giving n/d plus a constant linear expression in x. Consequently rescaling the cutoff probability by 2^((n^2-(d mod 2)n)/(2d)) gives positive finite limits in every residue mod 2d. The limiting sums and the conditional law of the individual ordered deviations are read from the same discrete Gaussian with the explicit odd-chain correction. The products have uniformly bounded reciprocals at fixed d; the subtracted alternating-form term is exponentially smaller, so dominated convergence applies. The no-linear-term 1/8 law is the d=4 instance.

## Replay

Check every partition of n through six against all labeled graph adjacencies at that order, distinguishing every nilpotent shape rather than just checking their totals.

```js
const pow=k=>1n<<BigInt(k);
function gl(n){let a=1n;for(let i=0;i<n;i++)a*=pow(n)-pow(i);return a;}
function sp(n){let a=pow((n/2)**2);for(let i=1;i<=n/2;i++)a*=pow(2*i)-1n;return a;}
function ort(n){if(!n)return 1n;return n%2?sp(n-1):pow(n-1)*sp(n-2);}
function alt(n){return n%2?0n:gl(n)/sp(n);}
function sym(n){return n?gl(n)/ort(n)+alt(n):1n;}
function count(a){
 let n=0,L=0,h=0,E=0,V=1n,W=1n,b=0,u=0,g=1n;
 for(let i=0;i<a.length;i++){
  const m=a[i],len=i+1;if(len%2===0&&m%2)return 0n;
  n+=m*len;L+=len*m*(m-1)/2;h+=m*m;E+=Math.ceil(len/2)*m;
  for(let j=0;j<i;j++)L+=m*a[j]*(j+1);
  b+=m*(m-1)/2;u+=m*(m-1)/2+(len%2)*m;
  V*=len%2?sym(m):alt(m);W*=alt(m);g*=gl(m);
 }
 const f=pow(L+E-u)*V-pow(L-b)*W, C=pow(n+2*L-h)*g, sum=ort(n)*f;
 if(sum%C)throw Error('nonintegral');
 return sum/C;
}
function prod(A,B){return A.map(a=>{let z=0;for(let j=0;j<B.length;j++)if(a>>j&1)z^=B[j];return z;});}
function rank(A){A=A.slice();let r=0;for(let j=0;j<A.length;j++){
 let i=r;while(i<A.length&&!(A[i]>>j&1))i++;if(i===A.length)continue;
 [A[i],A[r]]=[A[r],A[i]];
 for(let k=r+1;k<A.length;k++)if(A[k]>>j&1)A[k]^=A[r];r++;
}return r;}
for(let n=1;n<=6;n++){
 const P=[],types=new Map();for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push([i,j]);
 for(let z=0;z<1<<P.length;z++){
  const A=Array(n).fill(0);P.forEach(([i,j],k)=>{if(z>>k&1){A[i]|=1<<j;A[j]|=1<<i;}});
  let R=A, prev=n, delta=[];
  for(let j=1;j<=n;j++){
   const r=rank(R);delta.push(prev-r);prev=r;if(!r)break;R=prod(R,A);
  }
  if(prev)continue;
  const a=delta.map((x,j)=>x-(delta[j+1]||0)),q=a.join();
  types.set(q,(types.get(q)||0n)+1n);
 }
 function rec(left,i,a){
  if(!left){const q=a.join(), d=types.get(q)||0n;if(count(a)!==d)throw Error(q);return;}
  if(i<=0)return;
  for(let k=0;k*i<=left;k++){
   const b=a.slice();b[i-1]=k;for(let j=0;j<i-1;j++)if(b[j]===undefined)b[j]=0;
   while(b.at(-1)===0)b.pop();
   rec(left-i*k,i-1,b);
  }
 }
 rec(n,n,[]);
 const totals=Array.from({length:n},(_,t)=>[...types].filter(([k])=>k.split(',').length<=t+1).reduce((s,[,x])=>s+x,0n).toString());
 console.log({n,nonempty:types.size,countsByPower:totals});
}
```
