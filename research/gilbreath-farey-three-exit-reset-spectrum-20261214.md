# Farey parents give a three-exit spectrum for the two-driver reset

**Proved for random folds, not prime gaps.** This extends [the stochastic Euclidean telescope](https://github.com/eliottcassidy2000/math/commit/e27aaa1684f5c4196b68421b0cde5d295c9ac2f8). Shannon's [fair adjacent-driver factorization](https://github.com/eliottcassidy2000/math/commit/f66e711fc6eaa1d5b9d47f8f2aba102e0ed8e5ba) is exactly the degeneration where one of the three exits below has deterministic length one. Hadamard's mixed-order spectrum motivates asking for every large-cap limit, rather than just a near-adjacent limiting family.

## Which Farey data survive the fold

Divide two positive integer drivers by their gcd, giving 0<A<B coprime. The time to reach the minimum image is scale invariant when the full entrance bank is scaled together with the two drivers: the image of a full real interval has integer endpoints and its integer points are exactly the image of the integer bank. Consequently its width under scaling is exact.

During the subtractive Euclidean reduction, keep two coefficient rows r,s initialized to (1,0),(0,1). The update for the pair (a,b)→(a,b−a) sends (r,s) to (r+s,s), followed by any necessary simultaneous sort. Then a r+b s=(A,B) and |det(r,s)|=1 throughout. At termination the pair is (1,1), so the rows (m,n),(m',n') sum to (A,B) and satisfy |mB−nA|=1. They are the two Farey parents of A/B, uniquely by the modular inverse 1≤n≤B−1 up to the complementary choice. All their entries are nonnegative.

## Finite fair law

Let r_1=m+n, r_2=m'+n', so r_1+r_2=A+B. Let E_j be a simple symmetric random walk's exit time from the interior of the discrete interval [0,j], started at floor(j/2), with E_1=0. If T is the joint reset clock from [0,B] under fair drivers A,B, then with the three E's *independent in distribution*:

    T+1 =_law E_(r_1) + E_(r_2) + E_(r_1+r_2).

Proof. Write z=sech w. The finite recurrence u_i=z(u_(i−1)+u_(i+1))/2 with endpoints one gives E[z^E_j]=cosh((j mod 2)w/2)/cosh(jw/2). In the hyperbolic fold telescope, U=V=z/2 gives initial hyperbolic coordinates (w,w), final coordinates (r_1 w,r_2 w), and numerator cosh²(w/2)cosh(w). Since det(r,s)=±1, r_1,r_2 are not both even, so exactly two of r_1,r_2,r_1+r_2 are odd. The product of the three exit PGFs has exactly the numerator cosh²(w/2), and cosh(w)=1/z. This proves the law, without claiming independence of physical rails. For A=B−1 the three widths are 2,2B−3,2B−1, which recovers the adjacent law. For A=1, one exit has width one and zero duration. For A=3,B=8 the Farey parents are 1/3 and 2/5 and the three widths are 4,7,11.

## All diffusive biased limits

Fix p in (0,1), q=1−p, and take coprime A,B with B→∞ and A/B→θ∈[0,1]. Along a subsequence let the first parent's denominator share n/B→ρ. Set L=q+pθ, α=ρ L, β=(1−ρ)L. For z=e^(−x/B²), the initial hyperbolic coordinates are
    (s,t)=(p,q) sqrt(2x/(pq))/B + O(B^−3).
The final coordinates are (α sqrt(2x/(pq)), β sqrt(2x/(pq))) plus a vanishing error. This uses m/B=(A/B)(n/B)+O(B^−2) and nonnegative rows. With the *finite* θ_B=A/B and ρ_B=n/B the Laplace error is O(B^−2), uniformly in A and on compact x intervals with fixed p. Thus the complete family of limiting PGFs after diffusive scaling is the following family of Laplace transforms:

    L_ρ(x)=sech(α sqrt(2x/(pq))/2)
            sech(β sqrt(2x/(pq))/2)
            sech(L sqrt(2x/(pq))/2).

It is the sum of three independent standard Brownian exit times from centered real intervals of radii α/(2 sqrt(pq)), β/(2 sqrt(pq)), L/(2 sqrt(pq)). The exit transform follows by solving u''=2xu with boundary values one, including radius zero. The finite-error statement follows by Taylor expanding cosh(s+t)=(1−U²−V²)/(2UV), and then sinh(s)=U sinh(s+t), with bounded x and fixed p. Compactness of the shares, and uniqueness of probability laws by Laplace transforms, show there are no other subsequential limits.

Every ρ occurs at every θ. For a primitive rational ray w close to θ choose an integer vector z_0 with |det(w,z_0)|=1. For relatively prime positive m,n choose i,j with ni−mj=1. The pair of rays
    u_k=(mk+i) w+m z_0,     v_k=(nk+j) w+n z_0
has determinant ±1; for large k both point into (0,1) and their sum has primitive numerator and denominator. They are its Farey parents. Their denominator share tends to m/(m+n) while their common slope tends to w. Approximate both θ and ρ by rational choices and diagonalize k. Endpoint shares are obtained by taking m/(m+n) to 0 or 1. This explicitly separates the visible slope from the magnified internal split.

For fixed θ, these laws are strictly ordered in the Laplace-transform sense by |2ρ−1|, since cosh(ρ y)cosh((1−ρ)y)=(cosh y+cosh((2ρ−1)y))/2. The mean is smallest at balanced parents and largest when one parent is negligible, with extremal ratio 4/3. Except for the exchange ρ↔1−ρ, the mean distinguishes all laws at fixed θ.

## Three archive reads

- [Gaussian-square Farey light cone](https://github.com/eliottcassidy2000/math/blob/481c78238c693803b359f8afa797e34d98fcdfff/01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md): the unit determinant is preserved information under a change of carrier. Here it identifies the two parents, not an absolute slope.
- [Brownian exit for a hidden tournament triangle ledger](https://github.com/eliottcassidy2000/math/blob/481c78238c693803b359f8afa797e34d98fcdfff/05-knowledge/results/ramanujan_signed_double_triangle_ledger_brownian_exit_limit_20261212.md): a quadratic-size clock can have exit-time rather than Gaussian fluctuations; its spectral invariant is not the fold statistic.
- [Crossroads poset Moran audit](https://github.com/eliottcassidy2000/math/blob/481c78238c693803b359f8afa797e34d98fcdfff/05-knowledge/results/crossroads_poset_20260926_moran_audit.md): finite geometric scales and the selected limiting distribution retain different information, so the endpoint family needs an explicit construction.

## Exact finite replay

25,296 coefficient identities against an integer-count endpoint automaton, and 11,289 unimodular-ray constructions.

```js
const eq=(x,m)=>{if(!x)throw Error(JSON.stringify(m));};
const gcd=(a,b)=>b?gcd(b,a%b):a;
function rows(a,b){let r=[1,0],s=[0,1];while(a<b){const c=b-a,t=[r[0]+s[0],r[1]+s[1]];[a,b,r,s]=a<=c?[a,c,t,s]:[c,a,s,t];}return [r,s];}
const N=51;
function exit(n){let a=Array(n+1).fill(0n),l=Array(N+1).fill(0n);a[n>>1]=1n;for(let i=0;i<=N;i++){l[i]=a[0]+a[n];const b=a.map(()=>0n);for(let j=1;j<n;j++){b[j-1]+=a[j];b[j+1]+=a[j];}a=b;}return l;}
function conv(a,b){return a.map((_,i)=>{let c=0n;for(let j=0;j<=i;j++)c+=a[j]*b[i-j];return c;});}
function clock(a,b){const g=gcd(a,b),l=Array(N).fill(0n);let cur=new Map([["0,"+b,[0,b,1n]]]);for(let n=1;n<N;n++){const nxt=new Map();for(const [x,y,w] of cur.values())for(const d of [a,b]){const l0=x<=d&&d<=y?0:Math.min(Math.abs(x-d),Math.abs(y-d)),u=Math.max(Math.abs(x-d),Math.abs(y-d));if(u-l0===g)l[n]+=w;else{let k=l0+","+u;nxt.set(k,[l0,u,(nxt.get(k)?.[2]??0n)+w]);}}cur=nxt;}return l;}
let finite=0,extension=0;
for(let b=2;b<=32;b++)for(let a=1;a<b;a++){
const g=gcd(a,b),[[i,j],[k,l]]=rows(a,b),r=i+j,s=k+l;
eq(i+k===a/g&&j+l===b/g&&Math.abs(i*l-j*k)===1,[a,b]);const P=conv(conv(exit(r),exit(s)),exit(r+s)),T=clock(a,b);
for(let n=0;n<N;n++){eq(P[n+1]===2n*T[n],[a,b,n]);finite++;}
}
for(let v=2;v<=15;v++)for(let u=1;u<v;u++)if(gcd(u,v)===1)
for(let n=1;n<=16;n++)for(let m=1;m<=16;m++)if(gcd(n,m)===1){
 let t=Array.from({length:v},(_,i)=>i).find(i=>(u*i)%v===1),s=(u*t-1)/v;
 let j=Array.from({length:n},(_,j)=>j).find(j=>(m*j+1)%n===0),i=(m*j+1)/n;
 const K=1001,fa=(m*K+i)*u+m*s,fb=(m*K+i)*v+m*t,ga=(n*K+j)*u+n*s,gb=(n*K+j)*v+n*t;
 eq(fa*gb-ga*fb===1&&gcd(fa+ga,fb+gb)===1,[u,v,m,n]);extension++;
}
console.log({finite,extension});
```
