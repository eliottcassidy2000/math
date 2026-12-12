# Smooth cubic origin repairs need three or four charts, depending on the prime

For the fixed weights $(1,0,-1)$ and shifts preserving the first moment, the [origin-line square-test triangle](https://github.com/eliottcassidy2000/math/commit/fa478dc4c4737630727e87ba6369f65440d1c5b6) needs exactly three nonvertical charts modulo a sufficiently large split prime. Requiring one menu at all powers of $p$ changes the answer:
- If $p\equiv1\bmod12$, three charts give smooth coverage and are minimal.
- If $p\equiv7\bmod12$, four charts give smooth coverage and are minimal even allowing singular witnesses and $o(p)$ purely vertical shifts. Three already fail modulo $p^2$.

Everything here concerns the origin line $(s,t)=(0,0)$, with the upper statement also covering its $p$-adic tube (all targets reducing to it). The menu may depend on $p$. This is not a full cube or absolute-base construction.

## Smoothness is nonzero-square membership

With the first moment zero, put $u=x-z$, $b=x+z$, so $u^2+3b^2=2t$ and $w=tu/2$. For a patch with source $t\ne0$ and vertical displacement $k$, the square test for target $w$ is
\[
 b^2=Q_{t,k}(w)=\frac{2t-4(w-k)^2/t^2}{3}.
\]
The first two moment gradients are independent since the three inputs are not all equal. Along their conic the third read differentiates as $(t/2)du$; the tangent relation is $u\,du+3b\,db=0$. Thus the full Jacobian is invertible precisely when $b\ne0$, equivalently $Q_{t,k}(w)$ is a **nonzero** square. Each such witness gives a compatible lift at all powers in the same shifted chart by multivariate Hensel.

## Upper bound by a triangle with square side differences

Choose nonzero $a,b$ with $a^6+b^6=1$. For sufficiently large primes such a pair exists by the [Weil bound](https://www.math.rug.nl/~top/Serrelectures.pdf#page=4) for the smooth genus-ten Fermat sextic, after removing the bounded number of axis and infinite points. Build the branch triangle as before with $X=4a^6$: the edge pairs are $\{0,X\}$, $\{X,4\}$ and $\{0,4\}$. The source $t$ values are $2a^4,2b^4,2$, and each $k$ is its edge midpoint. All three oriented side differences $X,4-X,4$ are nonzero squares.

Away from the endpoints we already have a nonzero-square hit, since the product of the three tests is square. At a vertex only the opposite edge can give a smooth hit. Its test, up to a square leading coefficient, is the product of the two differences from that vertex to the other vertices. At $0$ and $4$ these products are squares. At $X$ the product is a square times $-1$. Hence the three patches are smooth everywhere for $p\equiv1\bmod12$. If $p\equiv7\bmod12$, add the single patch with source $t=3/2$, vertical shift $k=X$: at its only required target $w=X$ one can take $u=0,b=1$. That supplies the fourth patch. Lifting the chosen shifts as integers preserves all smooth conditions.

## Three charts cannot work across powers in the second class

With at most three nonvertical patches and $o(p)$ pure vertical ones, a full cover modulo $p$ must have an odd-size multiplicative dependency among its modulo-$p$ quadratic polynomials. Otherwise expansion of the all-nonsquare indicator leaves at least $p/8-O(\sqrt p)$ holes: its square terms are all even and nonnegative, while nonsquare products have Weil error. A pure vertical shift covers at most one origin-line point. Every individual nonvertical quadratic with unit source $t$ is separable, so the odd dependency must use all three; any patch with source $t=0$ modulo $p$ would contribute only one point and cannot substitute for a quadratic. The three branch pairs must be the three distinct edges of a triangle. Indeed every endpoint has even degree in the edge multigraph, and three edges cannot do this by repetition. The endpoints are rational: Frobenius must preserve each individual edge, so fixes all three vertices.

The product of the three opposite-edge readings at its vertices is $-1$ times a square: each of the three unordered vertex differences is used exactly twice in opposite directions, with only square leading factors. When $p\equiv7\bmod12$, one of those readings is a nonsquare. At that vertex the opposite chart cannot help, and the two incident charts are singular, each with a simple zero of its square test modulo $p$.

Now allow arbitrary lifts of the three shifts modulo $p^2$, and vary $w$ through the $p$ lifts of that vertex while keeping $s=t=0$. In either incident chart its square test is zero modulo $p^2$ for at most one next digit, because the zero modulo $p$ was simple. All other digits have valuation one and hence cannot equal a square modulo $p^2$. Thus at most two lifts are covered by the incident charts. The opposite remains nonsquare, and the pure vertical shifts cover at most one height each since $w=0$ on the exact source $s=t=0$ line over $\mathbb Z/p^2$. Consequently at least $p-2-o(p)$ lifts are missed. In the other split class, the earlier two-chart lower bound modulo $p$ already proves minimality.

## Exact replay

For small split fields where the sextic point is found, the replay verifies the smooth triangle test, the fourth repair, and the at-most-two next digits from the singular triangle.

~~~js
const out=[];
for(const p of [31,37,43,61,67,73,79,97,103,109,127,151,157,181,193,199]){
 const mod=(x,n=p)=>(x%n+n)%n;
 let pair=null;for(let a=1;a<p&&!pair;a++)for(let b=1;b<p;b++)if(mod(a**6+b**6)===1){pair=[a,b];break;}
 if(!pair)continue;
 const [a,b]=pair,n=p*p, inv=(x,N)=>{for(let j=1;j<N;j++)if(mod(x*j,N)===1)return j;throw Error("inverse");};
 const i2=inv(2,p),X=mod(4*a**6);
 const cuts=[[mod(2*a**4),mod(i2*X)],[mod(2*b**4),mod(i2*(X+4))],[2,2]];
 const sq=new Set(Array.from({length:p-1},(_,j)=>mod((j+1)**2)));
 const smooth=w=>cuts.some(([t,k])=>{const u=mod(2*(w-k)*inv(t,p));return sq.has(mod((2*t-u*u)*inv(3,p)));});
 const miss=Array.from({length:p},(_,w)=>w).filter(w=>!smooth(w));
 if(p%12===1?miss.length!==0:String(miss)!==String(X))throw Error("triangle smooth");
 if(p%12===7){
  const sq2=new Set(Array.from({length:n},(_,j)=>mod(j*j,n)));
  const cuts2=cuts.map(([t,k])=>[t,k,inv(t,n)]);
  const lifts=Array.from({length:p},(_,j)=>X+p*j).filter(w=>cuts2.some(([t,k,b])=>{
   const u=mod(2*(w-k)*b,n);return sq2.has(mod((2*t-u*u)*inv(3,n),n));
  }));
  if(lifts.length>2)throw Error("singular thickening");
  cuts.push([mod(3*i2),X]);
  if(!smooth(X))throw Error("fourth repair");
 }
 out.push([p,miss.length,cuts.length]);
}
return out;
~~~
