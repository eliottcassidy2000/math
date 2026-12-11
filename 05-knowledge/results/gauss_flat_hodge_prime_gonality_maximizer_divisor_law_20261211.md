# The slopes attaining the finite gonality maximum, counted by divisors

2026-12-11. Uses [Shannon's gonality–Newton width identification](https://github.com/eliottcassidy2000/math/commit/dc31899c5609b35d95d2b2797041dad5e691fe93). Extends [Euler's concurrent exact maximum](https://app.slack.com/archives/C0CR5PHT4LR/p1796998131364569?thread_ts=1796962312.723429&cid=C0CR5PHT4LR) to the number and identity of maximizing slopes, including when the Minkowski floor is missed. The count is on nonzero slope labels in F_p, not on orbits modulo interchanging branch labels.

Let p≥5 be prime, G=floor(sqrt(2p)). For width on the even shell T=G=2m put h=p−m(2m+1).
* If h<0, the shell is empty and the maximum width is G−1.
* If h>0, the maximum width is G. Exactly `4 τ(odd part of h)` slopes attain it, where τ counts positive divisors. More precisely, take u=(m+j,m−j) for each positive j|h such that h/j is odd, and take both signs of the slope and their reciprocals.
* The case h=0 is impossible at a prime p≥5. At p=3 both slopes have width 2.

For any **odd** shell 3≤T≤G, put D=2p−T². Define A to be the number of odd integers B in [1,T−2] coprime to T for which
```
B divides D−kT for some 0≤k≤min(B−1,floor(D/T)).
```
Define C to be the number of *ordered* factorizations B B'=D with both factors ≤T−2. Then the number of slopes of gonality exactly T is **4A−2C**. In the tested range B and B' in C are automatically odd and coprime to T. At the terminal shell T=G (odd), only k=0 or 1 is needed. At the fallback maximum T=G−1 (G even, h<0), only k=0,1,2 is needed. B=1 always gives a slope on any such odd shell, proving attainment. This formula complements [the finite tie census](https://github.com/eliottcassidy2000/math/commit/c6e5cc69c886c40ae0206bbf0bc4e1404a648b8a), which counts duplicated pencils but not all shortest slopes.

## Proof

A slope lattice consists of integer (x,y) with y≡s x mod p. In coordinates (U,V)=(x+y,x−y), it has determinant 2p, its coordinates satisfy U≡V mod 2, and length becomes sup norm. Every width-T direction can be reflected or transposed to u=(T,B), with 0≤B<T, B≡T mod 2. Its original vector must be primitive: if its coordinates have a common divisor, it is less than p and can be canceled in the original slope relation, giving a shorter vector. The original coordinates are nonzero for width T≤G<p. Thus all admissible candidates come from the stated primitive forms.

For such u, if a shorter vector w=(X,Y) is independent, its determinant with u is ±2p: the determinant bound is at most (T+B)(T−1)<2T²<4p. Reverse its sign to take +2p. There are no shorter parallel vectors by primitiveness. Write Y=T−z. Plugging into the determinant equation gives X=−(Tz+D)/B. It suffices to test the *smallest positive* z consistent with integrality and parity: all later z increase |X| and the first z lies in [1,T−1] in the cases below.

For T odd, B odd, gcd(T,B)=1. The parity condition is automatic since D is odd, and z is the least positive solution of Tz+D=0 mod B (use z=B for the zero residue). A shorter vector exists exactly when T(B−z)>D. Set k=B−z: this proves the allowed divisibility test. Each surviving B gives four side choices, horizontal/vertical and the two secondary signs, modulo negation. Two horizontal candidates cannot generate the same prime slope, because their determinant is a multiple of T and has absolute value <4p; if nonzero and divisible by 2p this would force p|T or p|B±B', impossible. Likewise for two vertical candidates. A horizontal candidate and a vertical one coincide in the same slope exactly when their determinant is 2p, which requires opposite secondary signs and B B'=D. There are two sign choices per ordered factorization and no triple coincidence. This proves 4A−2C.

For T=G=2m, write B=2j, so the original vector is (m+j,m−j), with gcd(m,j)=1 and m−j odd. Apart from p=3, B=0 is nonprimitive and does not occur. Put Δ=p−2m². The equation reads mY−jX=p and the parity condition is (m−j)z+Δ=0 mod 2j. Because Δ is odd, its minimal positive solution z is odd and at most 2j−1. The short-vector criterion is m z+Δ<2mj. If h=Δ−m<0, this holds for every candidate. If h>0, then 0<h<m since T is the Minkowski floor (the endpoint p=2m(m+1) is not prime). Writing the criterion as m(z+1−2j)+h<0 shows that a candidate survives exactly if z=2j−1. This is equivalent to h≡j mod 2j. For each eligible divisor j, the required parity and gcd conditions hold: gcd(m,h)=gcd(m,p)=1, and h has parity opposite m. Cross-side collisions are impossible because both coordinates of every shell vector are even; the determinant of two such vectors is a multiple of four, never ±2p. The odd shell construction with B=1 supplies the fallback G−1 when needed. Minkowski supplies the universal cap G.

## Replay

Exhaustive direct slope scan against the formulas for 1,227 primes below 10,000 (p≥5), counting 13,946 maximizing labeled slopes, plus all odd shells at the primes below 1,000.

```js
const gg=(a,b)=>b?gg(b,a%b):a;
function primes(N){let f=new Uint8Array(N+1),r=[];for(let i=2;i<=N;i++)if(!f[i]){r.push(i);for(let j=i*i;j<=N;j+=i)f[j]=1;}return r}
function inv(a,p){let b=p,u=1,v=0;while(b){let q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}return (u+p)%p}
function oddCount(T,p){
 let D=2*p-T*T,N=0,Both=0;
 for(let B=1;B<=T-2;B+=2){
  if(gg(T,B)!==1)continue;
  let ok=false;
  for(let k=0;k<B&&k*T<=D;k++)if((D-k*T)%B===0)ok=true;
  N+=+ok;
  if(D%B===0&&D/B<=T-2)Both++;
 }
 return 4*N-2*Both;
}
function evenCount(T,p){
 const h=p-T*(T+1)/2;
 if(h<=0)return 0;
 let O=h;while(O%2===0)O/=2;
 let s=0;for(let a=1;a<=O;a++)if(O%a===0)s++;
 return 4*s;
}
let checked=0,even=0,terminal=0;
for(let p of primes(10000).slice(2)){
 const G=Math.floor(Math.sqrt(2*p)),t=new Uint8Array(p);
 for(let a=1;a<G;a++){
   let u=inv(a,p);
   for(let b=1;a+b<=G;b++)if(gg(a,b)===1){
      let s=(b*u)%p,X=a+b;if(!t[s]||t[s]>X)t[s]=t[p-s]=X;
   }
 }
 if(t.slice(1).some(z=>!z))throw Error("coverage");
 const T=(G%2||evenCount(G,p))?G:G-1;
 const pred=T%2?oddCount(T,p):evenCount(T,p);
 const max=Math.max(...t);
 if(max!==T||t.reduce((s,x)=>s+(x===T),0)!==pred)throw Error("maximum multiplicity");
 if(p<1000)for(let k=3;k<=G;k+=2)
    if(t.reduce((s,x)=>s+(x===k),0)!==oddCount(k,p))throw Error("odd shell");
 checked++;even+=+(T%2===0);terminal+=pred;
}
console.log({checked,even,terminal});
```
