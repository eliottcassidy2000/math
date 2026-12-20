# The wheel cost of a one-ended alternating Gilbreath certificate

For [Euler's unit transport pattern](https://github.com/eliottcassidy2000/math/blob/afc0ce0ec7d4ab32d8e51aef023eb987ea542252/research/euler-gilbreath-one-ended-alternating-unit-transport.md) of length 2m, use positive half-gaps (x,a,b,a,b,…,a), a≠b, and x=b+ε with ε=±1. Let T(m) be the least a+b over all-wheel admissible words of that form. Then **log T(m)=m+o(m)**. The exact minimum is the odd primorial through m for **every 5≤m≤200**, checked with explicit wheel witnesses; the first three minima at m=2,3,4 are 4,6,9. Admissibility alone does not supply consecutive primes.

## Interval wheel

Write t=a+b. In half-offset units the 2m+1 marks are the sentinel 0 and two rails of m marks, at x+jt and x+a+jt for 0≤j<m. Each odd p≤m must divide t, since otherwise a rail covers the whole wheel. Primes p>2m+1 cannot be covered. For p|t there are at most three marks on the wheel; the only nonautomatic test is p=3, when a≡0 or a≡ε mod 3 exactly ensures a residue is omitted.

For m<p≤2m+1 not dividing t, translate and divide by t to make the second rail [0,m−1] modulo p. The other rail is that interval minus r=a/t, with r in [0,p−1]; the sentinel is z=−1−ε/t. Put ℓ=p−m. The common holes of the two rails number
```
max(0,ℓ−r)+max(0,ℓ−(p−r)).
```
If there is exactly one common hole, the sentinel fills it precisely if z and (z+r) mod p are both in [m,p−1]. Accordingly zero holes fails, two or more pass, and the one-hole case needs the marked endpoint. This is an exact projection, not an independence heuristic.

## Matching exponential upper bound

Let P be the odd prime product through m and Q the odd prime product in (m,2m+1]. For m≥3 choose a=Q and let t be the least positive multiple of P with t≥Q+2. Then b=t−Q≥2, and a≠b since P≥3 is coprime to Q. Pick ε congruent to a mod 3; this works since Q is a unit mod 3. For any p>m in the tested range, p divides a. If p divides t as well, at most three marks occur and p>3. Otherwise the two rails coincide, so the only possible problem is p=m+1, when the one common hole is m and the sentinel z=m would force ε/t=0, impossible. Therefore all wheels pass. This proves
```
P ≤ T(m) ≤ P ceil((Q+2)/P) ≤ Q+P+1.
```
The prime number theorem in the Chebyshev-theta form gives log P=m+o(m) and log Q=m+o(m); the two bounds give the claimed scale. This sharpens the rate of the necessary primorial condition without asserting that the smallest admissible word can be realized on primes.

## Exact finite replay

The arithmetic creates candidates from the most restrictive wheels first. It never infers an admissibility result from a sampling probability: every witness is checked directly by listing its residues at every relevant prime. The small minima exhaust every smaller multiple of P. All larger finite values match the proven lower bound.

```js
const setup=()=>{
const P=Array.from({length:499},(_,i)=>i+3).filter(n=>n%2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,j)=>j+2).every(a=>n%a));
function prod(ps){return ps.reduce((x,p)=>x*BigInt(p),1n);}
const mod=(x,p)=>(x%p+p)%p;
function test(m,T,a,e){
const b=T-a;if(a<1n||b<1n||b===a||b+BigInt(e)<1n)return false;
for(const p of P){if(p>2*m+1)break;const x=Number(a%BigInt(p)),d=Number(T%BigInt(p));
 if(!d){if(p===3&&new Set([0,mod(e-x,p),mod(e,p)]).size===3)return false;continue;}
 if(p<=m)return false;
 let I=1;while(I*d%p!==1)I++;
 const r=mod(x*I,p),l=p-m,k=Math.max(0,l-r)+Math.max(0,l-(p-r));
 if(!k)return false;
 if(k===1){const z=mod(-1-e*I,p);if(z>=m&&mod(z+r,p)>=m)return false;}
}return true;}
function brute(m,T,a,e){
const b=T-a,x=b+BigInt(e);if(a<1n||b<1n||a===b||x<1n)return false;
const s=[0n];for(let j=0;j<m;j++)s.push(x+BigInt(j)*T,x+a+BigInt(j)*T);
return P.filter(p=>p<=2*m+1).every(p=>new Set(s.map(x=>x%BigInt(p))).size<p);
}
return {P,prod,test,brute};};const {P,prod,test,brute}=setup();
const md=(a,p)=>(a%p+p)%p;
function allow(m,T,p,e){let d=Number(T%BigInt(p));if(!d)return p===3?[0,md(e,3)]:Array.from({length:p},(_,i)=>i);let I=1;while(I*d%p!==1)I++;
return Array.from({length:p},(_,i)=>i).filter(a=>{let r=a*I%p,l=p-m,k=Math.max(0,l-r)+Math.max(0,l-(p-r)),z=md(-1-e*I,p);return k>1||(k===1&&!(z>=m&&md(z+r,p)>=m));});}
let seed=98231n, rnd=()=>{seed=(seed*6364136223846793005n+1442695040888963407n)%(1n<<1024n);return seed>>32n;};
for(let m=2;m<=200;m++){
 const T=prod(P.filter(p=>p<=m)),U=prod(P.filter(p=>p>m&&p<=2*m+1));let found=null;
 if(m>=3){const sum=((U+T+1n)/T)*T;if(!brute(m,sum,U,U%3n===2n?-1:1))throw Error("construction "+m);}
 if(m<=4){for(let n=T;n<=9n&&!found;n+=T)for(let a=1n;a<n&&!found;a++)for(let e of [-1,1])if(brute(m,n,a,e)){found=[n,a,e];break;}
 if(!found||found[0]!==[4n,6n,9n][m-2])throw Error("small minimum");continue;}
 for(const e of [-1,1]){
 const slots=P.filter(p=>(p===3||p>m)&&p<=2*m+1).map(p=>[p,allow(m,T,p,e)]).sort((a,b)=>a[1].length/a[0]-b[1].length/b[0]);
 let M=1n, sub=[];for(const [p,A] of slots){if(M*BigInt(p)>T/20n)break;M*=BigInt(p);sub.push([p,A]);}
 const Q=sub.map(([p,A])=>{const b=M/BigInt(p);let I=1n;while(b*I%BigInt(p)!==1n)I++;return [A,b*I];});
 for(let i=0;i<1200;i++){let a=Q.reduce((s,[A,w])=>s+BigInt(A[Number(rnd()%BigInt(A.length))])*w,0n)%M;a+=M*(rnd()%(1n+(T-1n-a)/M));if(test(m,T,a,e)){if(!brute(m,T,a,e))throw Error("wheel "+m);found=[a,e];break;}}
 if(found)break;}
 if(!found)throw Error("no primorial witness "+m);
}
```
