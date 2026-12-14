# Sharp spectral coercivity from terminal prime residue cuts

Use the [robust cut count for a first-failure collar](https://github.com/eliottcassidy2000/math/blob/162d189af513d63cb5b004aa1c614375cec74490/research/gilbreath_terminal_prime_transition_robust_cut_20261214.md) and the atlas's [prime-ending circulation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md). The transfer is from directed prime-transition counts to a spectral statement about every real or complex residue observable. No sign expectation, approximate reversibility, or independent gaps enters it.

Close a finite word of residue classes by adding the one edge from last to first, as a bookkeeping device only. Let n_ij count its directed edges and h be the number of possible reduced classes. The closed counts balance exactly at every vertex. Suppose every nonempty proper cut has at least K edges in each direction already before closing (or just use the minimum cut of the closed word). On the symmetric graph set w_ij=(n_ij+n_ji)/2 for i≠j. Its Laplacian energy is
```
E(f) = Σ_(i<j) w_ij |f_i−f_j|².
```
Loops never enter this energy. If L is the directed Laplacian (Lf)_i=Σ_j n_ij(f_i−f_j), then Re⟨f,Lf⟩=E(f) by balance.

## The sharp constant

For every observable f on the h labels,
```
E(f) ≥ K (2−2cos(π/h)) Σ_i |f_i−mean(f)|².
```
First take f real, sort its values, and write d_i≥0 for consecutive spacings. A weighted edge from position a to b costs w_ab(d_a+…+d_(b−1))². This is at least w_ab Σ_(a≤i<b) d_i². On summing, the coefficient at each d_i² is the cut weight separating sorted positions i and i+1, hence at least K. Therefore E(f) is at least K times the path graph energy of the sorted word. The nonzero Laplacian spectrum of the h-vertex path consists of 2−2cos(jπ/h), j=1,…,h−1: substitute the vectors cos((i−1/2)jπ/h) at vertices i=1,…,h into the interior recurrence and reflected endpoint equations. Sorting preserves variance. For complex f, apply the real inequality to each component.

The constant cannot be improved using just the cut floor: repeat a walk up and back on the h-vertex path K times, giving w_(i,i+1)=K. The first nonconstant path eigenvector attains equality. Loops can be inserted to make every residue have its own loop without changing this witness. This extremizer is a word model, not a claim about the actual primes.

## An explicitly balanced transition operator

Let D be the maximum number of non-loop outgoing edges from any label. Define the lazy operator P=I−L/(2D). Its row and column sums are 1, so constants and mean-zero observables are preserved. By Cauchy-Schwarz, ||Lf||²≤D Σ_ij n_ij|f_i−f_j|²=2D E(f). Expansion of the norm yields
```
||Pf||² ≤ ||f||² − E(f)/(2D).
```
Thus on mean-zero observables the squared norm contracts by a factor at most 1−K(2−2cos(π/h))/(2D). In an actual first-failure collar the cited cut theorem gives K≫N^(5/12−η) for each fixed η>0 and fixed modulus q≥3, whereas D≤N+O(1). The resulting lazy contraction takes O_(q,η)(N^(7/12+η)) iterations for a fixed factor. This operator is constructed from empirical edge counts and artificial holding probabilities. It is not a stochastic model for the next prime. The conclusion controls all residue contrasts, but does not bound the integer mod-3 phase in the remaining 6→2 case.

## Small actual illustration

In the final 4,096 transitions through prime 180,533, after closing the word, the exact min cuts for moduli 4, 7, 11 are respectively 1,199, 620, 387. The corresponding lower bounds on the symmetric gap are about 2,398, 166.13, 37.88; the computed gaps are about 2,398, 727.11, 391.06. For two labels the inequality is always exact. These are ordinary actual-prime windows, not hypothesized first failures. The min cuts are integer calculations; the illustrated eigenvalues are numerical.

```js
console.log((() => {
const N=180533,z=new Uint8Array(N+1),p=[];
for(let q=2;q*q<=N;q++)if(!z[q])for(let j=q*q;j<=N;j+=q)z[j]=1;
for(let q=3;q<=N;q+=2)if(!z[q])p.push(q);
let last=p.slice(-4097);
const gcd=(a,b)=>b?gcd(b,a%b):a;
function eig(A){const h=A.length;
 for(let it=0;it<100*h*h;it++){let a=0,b=1;for(let j=0;j<h;j++)for(let k=j+1;k<h;k++)if(Math.abs(A[j][k])>Math.abs(A[a][b])){a=j;b=k;}
 const x=A[a][b];if(Math.abs(x)<1e-9)break;
 const theta=.5*Math.atan2(2*x,A[b][b]-A[a][a]),c=Math.cos(theta),s=Math.sin(theta),aa=A[a][a],bb=A[b][b];
 for(let k=0;k<h;k++)if(k!==a&&k!==b){const u=A[a][k],v=A[b][k];A[a][k]=A[k][a]=c*u-s*v;A[b][k]=A[k][b]=s*u+c*v;}
 A[a][a]=c*c*aa+s*s*bb-2*c*s*x;A[b][b]=s*s*aa+c*c*bb+2*c*s*x;A[a][b]=A[b][a]=0;
 }return A.map((r,i)=>r[i]).sort((a,b)=>a-b);
}
function calc(q){
 const v=Array.from({length:q},(_,i)=>i).filter(i=>gcd(i,q)===1),h=v.length;
 const n=v.map(()=>v.map(()=>0));
 for(let i=0;i<last.length;i++){const x=v.indexOf(last[i]%q),y=v.indexOf(last[(i+1)%last.length]%q);n[x][y]++;}
 let K=Infinity;for(let m=1;m<(1<<h)-1;m++){let w=0;for(let i=0;i<h;i++)for(let j=0;j<h;j++)if((m>>i&1)&&!(m>>j&1))w+=n[i][j];K=Math.min(K,w);}
 const A=n.map((row,i)=>row.map((x,j)=>i===j?row.reduce((s,v,j)=>s+(i===j?0:v),0):-(x+n[j][i])/2));
 const lower=K*(2-2*Math.cos(Math.PI/h)), actual=eig(A)[1];
 if(actual<lower-1e-6)throw Error(q);
 return {q,h,K,lower,actual};
}
return [4,7,11].map(calc);
})());
```
