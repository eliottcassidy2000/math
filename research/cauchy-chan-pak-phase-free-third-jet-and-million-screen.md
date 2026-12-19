# A phase-free third digit, and the singular screen through one million

Start from [Abel's singular second-digit test](https://github.com/eliottcassidy2000/abstract-structures/blob/92e9e05c068e61dbe88507d33762ddcd4ebfd481/abstract-concepts/tribonacci-singular-jet-without-phase-scan.md). On the maximal-short cubic branch p≡1 mod 3, the screen through **1,000,000** finds **12,116** eligible primes and **12,061** singular clock–prime pairs, of which **none survive modulo p²**. The counts by clock are 4,022 (II), 4,124 (IP), and 3,915 (PP). No eligible prime had a vanishing first derivative operator. This is only a finite result.

There is also a new third-digit rule: the discriminant of a quadratic computed at a normalized projective point tells us whether the singular class splits or dies, *without locating its base phase*. At 5 the rule gives the two simple branches of the interval–interval clock, agreeing with the [direct five-adic lift](https://github.com/eliottcassidy2000/math/blob/38841c881f220a1eb28ee7f03375330f9b54fe91/research/euler-chan-pak-uniform-return-five-adic-split.md).

## Normalize the phase rather than locating it

Let p≥5 be irreducible, θ have actual field order d with injective projective action on its generated group, and Y=θ^d=1+pB with β=B mod p nonscalar. Let ℓ read the constant coefficient. Let z be a chosen nonzero representative of the common kernel ℓ(z)=ℓ(βz)=0. Assume the orbit of the seed x visits its projective point. Normalize y=x[z/x̄], with brackets denoting the multiplicative Teichmüller lift; then ȳ=z.

Write θ=[θ̄]·U with U principal. At the unknown base phase j, projectivity means that z/x̄=cθ̄^j for a base-field scalar c. Multiplicativity gives
```
x θ^(j+d k) = [c]⁻¹ y U^(j+d k)
            = [c]⁻¹ y Y^(k+j/d).
```
Here Y^v for v∈Z_p is defined by its binomial expansion; d is prime to p. The translation k↦k+j/d is a bijection on every finite p-adic digit space. This proves a **phase-free count at every precision**: take ℓ(yY^v) on the whole v-space. It does not give the absolute residue of the phase j, and does not need to. At precision p^s the Teichmüller lift can be taken by an ordinary power p^(3e) for any 3e≥s−1.

## Quadratic and subsequent simple lifting

If the singular second digit survives, ℓ(y) ≡ 0 mod p². Also ℓ(yB) ≡ 0 mod p by definition. Thus modulo p³ the normalized read divided by p² is
```
q(v) = A + C v + D binom(v,2),
A = ℓ(y)/p² mod p,  C = ℓ(yB)/p mod p,  D = ℓ(zβ²) mod p.
```
The coefficient D is nonzero: 1,β,β² are a field basis, so their three independent trace-dual reads cannot annihilate z. The discriminant is (C−D/2)²−2DA. Thus the number of third-digit branches is 0, 1, or 2 according as this is a nonsquare, zero, or a nonzero square. The translation from the unknown phase changes the center of the quadratic but not its discriminant (changing the scalar representative scales it by a square).

For p≥5 the coefficients of p^(m−2) binom(v,m) for m≥3 are all divisible by p and converge to zero p-adically: m−2−v_p(m!)≥1. Therefore the normalized analytic function has the same reduction and derivative as q modulo p. Every simple quadratic root lifts uniquely to a root of the normalized read at every higher precision. In the full exponent modulus d·p^(s−1) for vanishing modulo p^s, each simple branch contributes p classes for s≥3 (one final unused digit). A repeated quadratic root needs more information; the discriminant-zero case is not resolved by this argument.

At p=5, d=31, the singular point can be z=θ and Y≡91+30θ+50θ² mod 125. The normalized II read has (A,C,D)=(0,4,1), giving v=0,3 mod 5. The IP and PP singular digits already fail modulo 25. These v-values use the Teichmüller origin rather than the observed companion phase.

## Million-prime replay

Irreducibility of the cubic is tested by invertibility of multiplication by θ^p−θ; this linear map has a kernel precisely when the polynomial has a linear factor. To find z, take the cross product of the two linear forms, avoiding both a p-point search and a clock walk. Field arithmetic uses exact JS Numbers through p≤10^6; lifted arithmetic modulo p² uses BigInt. The smaller replay also reproduces the earlier 83 eligible primes and 79 singular pairs through 4,000.

```js
function scan(limit){
const mark=new Uint8Array(limit+1),prime=[];for(let x=2;x<=limit;x++)if(!mark[x]){prime.push(x);if(x*x<=limit)for(let y=x*x;y<=limit;y+=x)mark[y]=1;}
const I=[1,0,0],X=[0,1,0],mod=(x,p)=>((x%p)+p)%p;
function mul(a,b,p){
let v=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)v[i+j]+=a[i]*b[j];
for(let i=4;i>=3;i--)for(let j=1;j<=3;j++)v[i-j]+=v[i];return v.slice(0,3).map(x=>mod(x,p));}
function power(a,n,p){let b=I;for(;n;n=Math.floor(n/2)){if(n%2)b=mul(a,b,p);a=mul(a,a,p);}return b;}
function bm(a,b,q){let v=[0n,0n,0n,0n,0n];for(let i=0;i<3;i++)for(let j=0;j<3;j++)v[i+j]+=a[i]*b[j];for(let i=4;i>=3;i--)for(let j=1;j<=3;j++)v[i-j]+=v[i];return v.slice(0,3).map(x=>x%q);}
function bp(a,n,q){let b=[1n,0n,0n];for(;n;n>>=1n){if(n&1n)b=bm(a,b,q);a=bm(a,a,q);}return b;}
const one=a=>a[0]===1&&!a[1]&&!a[2];
const seeds=[[81281,94856,95481],[82467,96660,97335],[83673,98496,99225]], out={eligible:0,singular:0,live:[],flat:[],byClock:[0,0,0]};
for(const p of prime){
if(p%3!==1)continue;
const v=power(X,p,p);v[1]=mod(v[1]-1,p);
// The determinant of multiplication by X^p-X is nonzero iff the cubic has no linear factor.
const b=mul(v,X,p),c=mul(b,X,p);
if(!mod(v[0]*(b[1]*c[2]-b[2]*c[1])+b[0]*(v[2]*c[1]-v[1]*c[2])+c[0]*(v[1]*b[2]-v[2]*b[1]),p))continue;
const M=p*p+p+1,d=M/3;
let n=d,P=[];for(const q of prime){if(q*q>n)break;if(n%q===0){P.push(q);while(n%q===0)n/=q;}}if(n>1)P.push(n);
if(!one(power(X,d,p))||P.some(q=>one(power(X,d/q,p))))continue;
const B=BigInt(p),Q=B*B, beta=bp([0n,1n,0n],BigInt(d),Q).map((x,i)=>Number((x-BigInt(I[i])+Q)%Q/B));
if(!beta.some(Boolean)){out.flat.push(p);continue;}
out.eligible++;
const z=[0,mul(beta,[0,0,1],p)[0],mod(-mul(beta,X,p)[0],p)];
if(!z.some(Boolean))throw Error("singular kernel");
const chi=x=>power([power(x,M,p)[0],0,0],(p-1)/3,p)[0], target=chi(z),A=[];
for(let i=0;i<3;i++){
 const a=seeds[i],r=a.map(x=>x%p);
 if(chi(r)!==target){A.push(null);continue;}
 out.singular++;out.byClock[i]++;
 const ni=power([power(r,M,p)[0],0,0],p-2,p);
 const t=mul(z,mul(power(r,M-1,p),ni,p),p).map(BigInt), u=bm(a.map(BigInt),bp(t,B**3n,Q),Q)[0];
 if(u%B)throw Error("zero residue");
 const j=Number(u/B);
 if(!j)out.live.push([p,i,z]);A.push(j);
}
if(A.every(x=>x!==null)&&mod(2*A[1]-A[0]-A[2],p))throw Error("midpoint");
}
return out;}

const a=scan(4000),b=scan(1000000);
if(a.eligible!==83||a.singular!==79||a.live.length||
   b.eligible!==12116||b.singular!==12061||b.live.length||b.flat.length||
   String(b.byClock)!=="4022,4124,3915")throw Error("screen");
console.log(a,b);
```

The screening endpoint is not a proof that singular lifts never survive, and says nothing by itself about exact Chan–Pak prime attainment.
