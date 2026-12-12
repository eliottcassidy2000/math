# Return phases split into a tame character address and a wild binomial algebra

Extend [Fermat's common return law](fermat_joint_frobenius_return_phase_dimension_20261212.md) and the [derived transport calculation](hadamard_derived_frobenius_return_transport_koszul_20261212.md). Spatial lengths N_j may now be arbitrary, and the difference read may select any nonzero eigenphase ζ_j via (S_j−ζ_j)^(k_j). **Tame compatibility decides which sectors exist, and a single explicit binomial algebra gives their multiplication as well as their chain lengths.** This is a finite Frobenius spectrum and gluing model, not an absolute shtuka.

## Which characters survive

Write d=ell·d0 for the coefficient degree, ell a p-power and p∤d0. Write N_j=P_j M_j with P_j its p-part. Work over a splitting field of the tame characters and the indicated ζ_j; for ζ_j in the base field the resulting dimension is unchanged on descent. In the coefficient normal-basis module, σ is the cyclic generator of F_q[Z]/(Z^d−1). Each eigenvalue λ in μ_(d0) has one chain of length ell, on which σ=λ(1+t) for t^ell=0.

The grid wrap gives S_j^(N_j)=σ^(c_j). A joint component selected by the ζ_j can occur **if and only if**
```
λ^(c_j) = ζ_j^(N_j)  for every j.
```
The solution set is empty or a coset of μ_g where g=gcd(d0,c_1,...,c_r). This tests joint compatibility, not separate existence of a root for each direction. It can be decided by a simultaneous linear congruence in a common cyclic group containing all tame roots.

On the relevant local eigenspace put X_j=(S_j/ζ_j)^(M_j)−1. This is an invertible formal change of coordinate from S_j/ζ_j−1 because M_j is a p-adic unit. The spatial cycle relation becomes
```
X_j^(P_j) = (1+t)^(c_j)−1.
```
For each matching λ the selected local algebra has rank ∏ P_j over the coefficient chain, not ∏ N_j: over that local chain the polynomial S_j^(N_j)−σ^(c_j) has M_j coprime primary factors of degree P_j by the distinct tame roots, and only ζ_j is retained. The bounded X_j monomials give a basis on this factor. The k_j-tests are replaced by X_j^(k_j) up to invertible scalars. Apply the previous shifted-slot minimum law with P_j in place of N_j and sum over the matching characters; the same holds for every Koszul grade.

## Remove the unit from each wild twist without changing the coefficient frame

The movement of powers within the slots matters for multiplication, as [Euler's different multiplication at equal return ranks](https://github.com/eliottcassidy2000/math/commit/6460737c3861d4f8c2e3644dc6fed8c8e1a5174c) shows. There is nonetheless a simplification. For c_j≠0, write c_j=s_j u_j with s_j a p-power and u_j a p-adic unit. Use the invertible substitution
```
Y_j=(1+X_j)^(u_j^(-1))−1.
```
The p-adic exponent means any integer approximation of sufficiently high precision in the truncated ring; a sufficiently large p-power of X_j is zero, so the result is independent of the approximation. Binomial laws commute with taking the P_j-th power and give Y_j^(P_j)=t^(s_j). We never change t or conjugate the coefficient Frobenius. For c_j=0 leave X_j in place and use t^infinity=0. Consequently, for each matching tame character the entire degree-zero algebra is
```
F_split[t,Y_1,...,Y_r]/(t^ell, Y_j^(P_j)−t^(s_j), Y_j^(k_j)).
```
Even the Koszul differential graded algebra has this normal form: each generator can be rescaled by the unit relating X_j^(k_j) and Y_j^(k_j). So the p-adic *valuations* of the twists matter, but their unit parts carry no further multiplicative data within a matched sector. The tame phases still govern where and how these local sectors descend.

For a prime-to-p enlargement of the coefficient degree, all existing λ sectors persist unchanged and only new tame characters can appear. Relative trace kills each new sector and acts by the extension degree on an old sector (under inclusion). Indeed it is the geometric sum of σ^d, which is the identity on old sectors and has invertible σ^d−1 on new ones. This is the tame counterpart of the asymmetric wild inclusion/trace rule.

As a control in characteristic three, use N=(3,2), tests (4,2), wraps (σ,1), and eigenphases (−1,1). The first sector requires λ=−1. Its dimensions at coefficient degrees 3,6,12,18 are therefore (0,4,4,4): the birth is tame and the wild chain has already saturated when it arrives.

## Literal replay

Direct elimination of wrapped shift equations in characteristics 2,3,5,7, with non-power spatial lengths and nontrivial base-field eigenphases. 964 grids, 472 nonzero cases. The replay checks ordinary joint kernels and the displayed sector birth; the ring substitutions are exact algebraic identities.
```js
const gd=(a,b)=>b?gd(b,a%b):a,mod=(a,p)=>(a%p+p)%p;
function pp(n,p){let z=1;while(n%p===0){n/=p;z*=p;}return z;}
function pow(a,b,p){let z=1;while(b--){z=z*a%p;}return z;}
function gen(p){for(let a=1;a<p;a++)if(new Set(Array.from({length:p-1},(_,i)=>pow(a,i,p))).size===p-1)return a;}
function form(p,d,N,c,k,e){
 const ell=pp(d,p),b=d/ell,L=b*(p-1)/gd(b,p-1),P=N.map(x=>pp(x,p));
 const choices=Array.from({length:b},(_,u)=>u).filter(u=>N.every((n,j)=>!mod((L/b)*u*c[j]-(L/(p-1))*n*e[j],L))).length;
 if(choices&&choices!==c.reduce(gd,b))throw Error("bad coset size");
 let total=0;for(let h=1;h<=ell;h++){
  let u=1;for(let j=0;j<P.length;j++){const s=c[j]?Math.min(ell,pp(c[j],p)):ell,a=Math.floor(k[j]/P[j]);u*=h<=s*a?P[j]:h<=s*(a+1)?k[j]%P[j]:0;}
  total+=u;
 }
 return choices*total;
}
function literal(p,d,N,c,k,e){
 let S=1;const stride=N.map(x=>{const z=S;S*=x;return z;}),n=S*d,P=new Array(n),inverse=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>j).find(j=>i*j%p===1)),gamma=gen(p);
 let rank=0;
 for(let j=0;j<N.length;j++){
  let tap=[1],z=pow(gamma,e[j],p);
  for(let u=0;u<k[j];u++){const Q=new Array(tap.length+1).fill(0);tap.forEach((v,i)=>{Q[i]=mod(Q[i]-z*v,p);Q[i+1]=mod(Q[i+1]+v,p);});tap=Q;}
  const terms=tap.map((v,i)=>[v,i]).filter(x=>x[0]);
  for(let slot=0;slot<S;slot++)for(let b=0;b<d;b++){
   const row=new Uint8Array(n),i=Math.floor(slot/stride[j])%N[j];
   for(const [v,h] of terms){const t=i+h,w=Math.floor(t/N[j]),m=(slot+(t%N[j]-i)*stride[j])*d+mod(b-w*c[j],d);row[m]=mod(row[m]+v,p);}
   for(let k0=0;k0<n;k0++)if(row[k0]){if(P[k0]){const a=row[k0];for(const [l,v] of P[k0])row[l]=mod(row[l]-a*v,p);}
    else{const a=inverse[row[k0]];P[k0]=[];for(let r=k0;r<n;r++)if(row[r])P[k0].push([r,row[r]*a%p]);rank++;break;}}
  }
 }
 return n-rank;
}
let seed=19271,rnd=n=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;};let checks=0,nonzero=0;
function test(p,d,N,c,k,e){
 const a=form(p,d,N,c,k,e),b=literal(p,d,N,c,k,e);
 if(a!==b)throw Error(JSON.stringify({p,d,N,c,k,e,a,b}));
 checks++;nonzero+=+(a!==0);return a;
}
for(const p of [2,3,5,7])for(let v=0;v<240;v++){
 const d=1+rnd(10),r=2+(v%5===0?1:0),N=Array.from({length:r},()=>1+rnd(6));
 if(N.reduce((a,b)=>a*b,1)*d>190)N[N.length-1]=1;
 test(p,d,N,N.map(()=>rnd(2*d+1)),N.map(()=>1+rnd(9)),N.map(()=>rnd(p-1)));
}
const birth=[3,6,12,18].map(d=>test(3,d,[3,2],[1,0],[4,2],[1,0]));
if(String(birth)!=="0,4,4,4")throw Error("birth");
console.log({checks,nonzero,birth});
```
