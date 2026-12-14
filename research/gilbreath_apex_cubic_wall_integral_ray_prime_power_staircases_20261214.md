# The cubic apex wall has exact integral staircases on its center ray

The [full rational depth-three repair](./gilbreath_depth_three_all_prime_moment_closure_cubic_defect_20261214.md) detects a cubic moment on the equal-increment ray. Here is the integral pairwise calculation, both for the primitive wall and on this ray for **every outer multiplicity**.

Use the original four named input coordinates and successive increments \(u,v,w\). The primitive comparison has weights \((-1,3,-3,1)\); set \(L=u-2v+w\), \(a=u-v\). Translate the common center to the second raw input by the invertible formal series change as in the [integral multiset theorem](./rule90_integral_virtual_multiset_lambda_overlap_20261214.md). The two products are
\[
 P=1+(v+w)T,\qquad N=(1-uT)(1+vT)^3 .
\]
The coefficient ideal of \(P-N\) is exactly
\[
 (L,\ 3va,\ 2v^3,\ v^4).
\]
In fact its successive coefficients after \(L\) are \(3va,\ 3av^2+2v^3,\ (a+v)v^3\); \(av^3\) is already in \((3va,2v^3)\). The modulo-three ideal is \((L,v^3)\), thick along the full reduced coincidence. At two it is \((L,va,v^4)\), with extra thickness confined to \(a=0\). With the physical jump \(2L\), the special fiber at two is instead \((L^2,v^2a^2,v^8)\); the odd special fibers are unchanged. These are literal coefficient ideals in the original coordinate-power convention, not a change of Frobenius on \(u,v,w\).

## The center ray with arbitrary multiplicity

Set \(u=v=w=d\). The repaired ideal for \(nL\), restricted to this ray's coordinate ring \(\mathbf Z[d]\), has in each homogeneous degree \(j\ge3\) coefficient subgroup \(G_j(n)\mathbf Z\) times \(d^j\). Write \(a_p=v_p(n)\). Then for odd \(p\)
\[
 v_p(G_j(n))=\max(0,a_p-\lfloor\log_p(j/3)\rfloor),
\]
whereas for \(p=2\)
\[
 v_2(G_3(n))=a_2+1,\qquad
 v_2(G_j(n))=\max(0,a_2-\lfloor\log_2(j/4)\rfloor)\quad(j\ge4).
\]
There are no equations in degrees below three. For the real facet, \(n=2\), this says simply **\((4d^3,2d^4,d^8)\)**. The cubic has order four, degrees four through seven have order two, and degree eight vanishes in the quotient. An odd \(p\)-part drops its valuation on the \(3p^s\) staircase; the dyadic part has its own first step and then drops on \(4\cdot2^s\).

To prove the formula put \(Z=dT\). On the ray,
\[
 P=1+2Z,\quad N=1+2Z-2Z^3-Z^4,\quad V=P/N-1=(2Z^3+Z^4)/N .
\]
The coefficient ideal of \(P^n-N^n\) is unchanged after dividing by the unit \(N^n\), so \(G_j(n)\) is the running gcd of the first \(j\) coefficients of \(\sum_{k\ge1}\binom nk V^k\). Use
\[
 v_p\binom nk\ge a_p-v_p(k),
\]
with equality at \(k=p^s\le p^{a_p}\): write \(k\binom nk=n\binom{n-1}{k-1}\) and use \(v_p(n-i)=v_p(i)\) for \(1\le i<k\).

At odd primes \(V\) starts in degree three with unit coefficient. Before degree \(3p^{s+1}\), every contributing index is less than \(p^{s+1}\), hence its binomial costs at least \(a_p-s\); at degree \(3p^s\) the term \(k=p^s\) alone attains this valuation as long as \(s\le a_p\). At two, the leading cubic of \(V\) is even and the quartic is odd. Degree \(j\) in \(V^k\) therefore has valuation at least \(\max(0,4k-j)\). For \(4\cdot2^s\le j<4\cdot2^{s+1}\), indices \(k<2^{s+1}\) have binomial cost at least \(a_2-s\); indices \(2^{s+1}\le k<2^{s+2}\) lose at most one more in that cost but pay at least one from the even cubic. Larger \(k\) cannot occur, since \(3k>j\). At the first degree \(4\cdot2^s\), only the term \(k=2^s\) attains the minimum, using its odd quartic in every factor. Degree three is the single coefficient \(2n\). This proves the running gcd laws. The replay checks 8,192 exact gcds for \(1\le n\le64\) through the degree of the multiset polynomial.

This is one physical wall and a formal ray in its coordinate space. It keeps the dyadic defect distinct from the rational cubic direction and from any integral compatibility among the 64 chambers. The atlas's unequal-weight collision card suggested retaining the elementary ideals at bad primes; the ladder's prime-budget and the equal-apex dyadic budget suggested checking the exact valuation before allowing higher reads to erase it. Nothing here bounds the actual prime wall.

~~~js
function verify(N=64){const prod=(a,b)=>{let c=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return c};const gcd=(a,b)=>{if(a<0)a=-a;if(b<0)b=-b;while(b)[a,b]=[b,a%b];return a;};const ps=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61];let A=[1n],B=[1n],checks=0;for(let n=1;n<=N;n++){A=prod(A,[1n,2n]);B=prod(B,[1n,2n,0n,-2n,-1n]);let g=0n;for(let j=3;j<B.length;j++){g=gcd(g,(A[j]??0n)-B[j]);let want=1n;for(const p of ps){let a=0,t=n;while(t%p===0){a++;t/=p;}if(p===2&&j===3){want*=2n**BigInt(a+1);continue;}let k=0,w=p===2?4:3;while(w*p<=j){w*=p;k++;}want*=BigInt(p)**BigInt(Math.max(0,a-k));}if(g!==want)throw Error([n,j,String(g),String(want)]);checks++;}}return checks;}
console.log(verify());
~~~
