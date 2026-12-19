# A projective first-digit test for two square-divisible return clocks

Extend the mod-p pair-intersection labels of [Kaczynski](https://github.com/eliottcassidy2000/math/blob/5a0a1aa8b7360cf7780ec4f23f3db7a9063702a5/research/chan-pak-cubic-clock-pair-intersection-base-field-labels.md) and [Riemann's five-adic pair checks](https://github.com/eliottcassidy2000/math/blob/d46a143655c063aa094159bd81a27c04729d52da/research/riemann-chan-pak-uniform-return-pairwise-zero-phases.md). The screen below is for ordinary pairs of clocks, not the single-clock singular lift. In the actual three return sequences the first additional eligible square overlap above 5 is at **719**: IP and PP are both 0 modulo 719² precisely at length **350468538 modulo 372212639**, and never both 0 modulo 719³.

## First-digit geometry

Let p≥5, G=X³−X²−X−1 irreducible mod p, A=Z/p²[X]/G, θ=X mod G, and E=p³−1. For a unit x set
    J(x) = the coefficients of θ and θ² in (x^E−1)/p mod p.
Division uses representatives mod p², and always makes sense since x^E=1 mod p. Multiplication of units adds J because the product of the two first-digit corrections vanishes mod p². Base-ring scalars have J=0.

For actual clocks with initial vectors S_i=(f_i(2),f_i(3),f_i(4)), the two reads on a phase element x=(x₀,x₁,x₂) are ordinary row products S_i·x and S_j·x, since the first three powers of θ shift the initial recurrence by zero, one, and two. If the two rows remain independent mod p, one of their 2×2 minors is a unit. Thus the whole joint projective zero at precision p² is represented by their integral cross product w. In the irreducible algebra w is a unit.

Assume this point is visited mod p, say [w]=[θ^b], and let L be the projective period mod p. Suppose J(θ)≠0. Then
    a common square phase exists iff det(J(w), J(θ))=0 in F_p.
Indeed, candidates are b+Lt. In the J plane they describe the affine line (b+Lt)J(θ), and L is a unit mod p. Conversely compare w to one such θ-power having equal J. Their ratio is scalar mod p, so after dividing by a base-ring scalar it is 1+py; J is then E times the two nonscalar coordinates of y mod p. Since E is a unit mod p, equal J makes the ratio scalar mod p² as required. There is one possible digit t if the determinant vanishes. The check is about existence only; no phase recovery is needed for the square screen. The reduction mod p is checked by the existing projective coset criterion, not assumed from a nonzero derivative.

## Finite audit and an explicit new overlap

Among irreducible primes 5≤p≤4000 at the maximal *allowed* order ((p²+p+1)/3 for p=1 mod 3; p²+p+1 otherwise), require nonzero J and independently marked pairs. Exactly 341 period-level pair contacts are eligible. Only (5, II/IP) and (719, IP/PP) pass the square test. This is a finite audit of this subset of primes, not an all-prime claim.

At 719 the projective period is 517681, and the unique joint initial class is s=516182 modulo 517681. Its second digit is 676, hence s=350468538 modulo 517681·719=372212639. At the next digit, written s+372212639 t, IP requires t=44 and PP requires t=78 modulo 719. Their cube-level conditions therefore conflict. The two ordinary simple lifts survive separately.

```js
const S=[[81281n,95481n,190337n],[82467n,97335n,193995n],[83673n,99225n,197721n]],T=[0n,1n,0n],I=[1n,0n,0n];
function mul(a,b,m){const c=Array(5).fill(0n);for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]=(c[i+j]+a[i]*b[j])%m;for(let i=4;i>=3;i--)for(let j=1;j<=3;j++)c[i-j]=(c[i-j]+c[i])%m;return c.slice(0,3).map(x=>(x+m)%m);}
function pow(a,e,m){let b=I;for(;e;e>>=1n,a=mul(a,a,m))if(e&1n)b=mul(b,a,m);return b;}
function ep(a,e,m){let r=1n;for(;e;e>>=1n,a=a*a%m)if(e&1n)r=r*a%m;return r;}
const eq=(a,b)=>a.every((x,i)=>x===b[i]);
function factors(n){const a=[];for(let d=2n;d*d<=n;d++)if(n%d===0n){a.push(d);while(n%d===0n)n/=d;}if(n>1n)a.push(n);return a;}
const pairs=[[0,1],[0,2],[1,2]],cross=(a,b)=>a.map((_,i)=>a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]);
let hits=[],eligible=0;
for(let p=5;p<=4000;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 if(Array.from({length:p},(_,x)=>x).some(x=>(x**3-x**2-x-1)%p===0))continue;
 const P=BigInt(p),M=P*P+P+1n,L=p%3===1?M/3n:M,Q=P*P,E=P**3n-1n;
 if(!eq(pow(T,L,P),I)||factors(L).some(d=>eq(pow(T,L/d,P),I)))continue;
 const jet=x=>pow(x,E,Q).slice(1).map(v=>v/P),u=jet(T);
 if(!u.some(Boolean))continue;
 for(const [i,j] of pairs){const x=cross(S[i],S[j]).map(v=>(v%Q+Q)%Q);
  if(!x.some(v=>v%P))continue;
  if(p%3===1&&ep(pow(x,M,P)[0],(P-1n)/3n,P)!==1n)continue;
  eligible++;const v=jet(x);
  if((v[0]*u[1]-v[1]*u[0])%P===0n)hits.push([p,i,j]);
 }
}
const p=719n,L=517681n,s=350468538n,m=p**3n;
const read=(i,s)=>pow(T,s-2n,m).reduce((z,u,j)=>z+u*S[i][j],0n)%m;
const v=[read(1,s),read(2,s)], requireNext=[1,2].map(i=>Array.from({length:Number(p)},(_,j)=>j).filter(j=>read(i,s+BigInt(j)*L*p)===0n));
if(JSON.stringify([eligible,hits,v.map(String),requireNext])!==JSON.stringify([341,[[5,0,1],[719,1,2]],["195928219","177317623"],[[44],[78]]]))throw Error("replay");
```
