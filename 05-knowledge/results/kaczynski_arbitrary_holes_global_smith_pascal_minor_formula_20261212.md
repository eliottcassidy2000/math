# All integral Smith levels from Pascal minors on the removed phases

2026-12-12. Complements [Euler's exact conductor formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797058727276899) and [Euler's clipped local Smith compression](https://app.slack.com/archives/C0CR5PHT4LR/p1797058742723869). The formula here is an **integer gcd** for each determinantal divisor, with only minors as large as the hole count. It does not require choosing or factoring into primes first.

Let H be s holes in {0,…,n}, k=n+1−s, and A the k-by-k monomial evaluation matrix on the surviving marks. For any r=0,…,k set t=r+s. For each 0≤j≤s choose j holes C⊂H and j row indices R⊂{0,…,n}. Let S be the t−j smallest indices of {0,…,k−1} not in R; discard a choice if fewer exist. Then the r-th determinantal divisor of A is exactly
    gcd_(j,C,R) [ (∏_(i∈S) i!) · det( binom(u,h) : u∈R, h∈C ) ].
Use determinant one on the empty choice, and absolute values for the gcd. The r-th Smith factor is the ratio of consecutive gcds.

Proof: in the monic falling-factorial basis the full evaluation columns are the Pascal columns multiplied by i!. Adjoin the s coordinate vectors of the deleted rows while keeping the first k evaluation columns. This enlarged n+1 square matrix has Smith list I_s ⊕ A: the appended coordinate vectors clear exactly the deleted rows. Multiply on the left by inverse Pascal. The first k columns become the coordinate columns i!e_i. For each hole h the other column becomes ((−1)^(u−h) binom(u,h))_u. Extracting signs from rows and columns of any minor leaves the determinant magnitude unchanged.

A minor of size t that uses j hole columns must contain the row of each selected factorial column, or it vanishes. Expanding at those factorial columns leaves exactly the j-by-j Pascal minor on the remaining row set R and the retained hole columns C. For fixed R,C,j, the gcd of the admissible products of t−j factorials is the product of the smallest t−j eligible factorials, since factorials form a divisibility chain. Taking the remaining gcd proves the formula. The enlarged matrix contributes s unit factors, so its t-th determinantal divisor is the desired one.

For a fixed hole bound this is polynomial-time in n without enumerating arbitrary surviving Vandermonde subsets: there are O_s(n^s) Pascal panels per Smith level. The r=k instance recovers the full determinant and the ratio with r=k−1 gives the conductor; intermediate levels retain the mixed small minors. An integer replay below compares all original minors against the formula in 537 cases with n≤6 and at most three holes.

```js

const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
const fact=[1n];for(let i=1;i<18;i++)fact.push(BigInt(i)*fact[i-1]);
const choose=(n,k)=>k<0||k>n?0n:fact[n]/fact[k]/fact[n-k];
const list=n=>Array.from({length:n},(_,i)=>i);
function *subs(A,k){if(!k){yield [];return;}for(let i=0;i<=A.length-k;i++)for(const B of subs(A.slice(i+1),k-1))yield [A[i],...B];}
function det(A){if(!A.length)return 1n;return A[0].reduce((s,x,j)=>s+(j%2?-x:x)*det(A.slice(1).map(y=>y.filter((_,i)=>i!==j))),0n);}
function compressed(n,H,r){
 const s=H.length,k=n+1-s,t=r+s;
 let g=0n;
 for(let j=0;j<=s;j++)if(t-j<=k)for(const R of subs(list(n+1),j)){
  const S=list(k).filter(i=>!R.includes(i));if(S.length<t-j)continue;
  const F=S.slice(0,t-j).reduce((p,i)=>p*fact[i],1n);
  for(const C of subs(H,j))g=gcd(g,F*det(R.map(i=>C.map(h=>choose(i,h)))));
 }
 return g;
}
function verify(n=6){
 let cases=0;
 for(let m=2;m<=n;m++)for(let s=1;s<=Math.min(3,m-1);s++)for(const H of subs(list(m+1),s)){
   const X=list(m+1).filter(x=>!H.includes(x)), k=X.length;
   const A=X.map(x=>list(k).map(j=>BigInt(x)**BigInt(j)));
   for(let r=1;r<=k;r++){
    let g=0n;for(const I of subs(list(k),r))for(const J of subs(list(k),r))g=gcd(g,det(I.map(i=>J.map(j=>A[i][j]))));
    if(g!==compressed(m,H,r))throw Error("different");cases++;
   }
 }
 return cases;
}
console.log(verify());
```
