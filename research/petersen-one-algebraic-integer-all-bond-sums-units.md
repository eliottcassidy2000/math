# One algebraic integer specializes all Petersen bond tests to units

The [primitive polynomial lift](petersen-universal-binary-polynomial-charge-primitive-bonds.md) had no missing characteristic over F_p(t), but did not pick one algebraic value of t. This note supplies an explicit positive algebraic integer θ, of degree at most **173**, for which every bond sum is a unit in Z[θ]. The coordinate polynomial degree stays at the optimal **four**. Neither the lower bound on coordinate-polynomial degree nor this upper bound determines the minimal number-field degree.

## Explicit specialization

Take the same Petersen labels: outer pentagon 0,…,4, inner pentagram 5,…,9, spokes i↔i+5. Assign vertices 0 through 8 the monomials t^e with e=(2, 0, 3, 0, 1, 0, 1, 1, 4); the root 9 takes the negative sum. For each bond shore S not containing 9 put F_S(t)=Σ_(i∈S) t^e_i. Inspecting the 191 shores shows that each has a **unique highest exponent**, so every F_S is monic. The certificate below gives 65 distinct polynomials. Their monic least common multiple L(t) in Z[t] has degree 173 and constant term zero (one singleton contributes t). Let θ be a positive real root of L(t)−1. Such a root exists by continuity between 0 and large positive t; in fact θ<1, since monic factors of the positive-coefficient bond polynomials have no positive real zeros, are positive at 1, and at least one bond polynomial has value greater than 1 there, so L(1)>1. Since L−1 is monic, θ is integral.

For every bond S, monic divisibility gives L/F_S∈Z[t], and hence F_S(θ)·(L/F_S)(θ)=1. The same column now works at **every prime ideal** of this one order and of the ring of integers of Q(θ), not just after selecting some coefficient field at each rational prime. The component-charge quotient argument makes each disconnected comparison a split inclusion: a component on a bond shore contributes a unit coordinate. In particular this is stronger than the earlier Z-flatness test. At the selected real embedding all nonroot charges are positive, and every bond shore avoiding the root has charge between θ⁴ and 9. This does not produce a norm comparison for general arithmetic coefficients, or a global Frobenius action.

For context, [the classical Skolem theorem as stated by Jarden](https://www.cs.tau.ac.il/~jarden/Articles/paper74.pdf#page=3) implies a qualitative simultaneous unit specialization for any primitive polynomial charge: the product of finitely many primitive bond polynomials is primitive by Gauss's lemma. The point of choosing monic bond sums here is to replace that qualitative theorem by a specific degree bound, one visible real embedding, and explicit inverses. The monic construction also gives a nonoptimal general specialization for any connected graph, by assigning distinct exponents off the root.

## Verification

```javascript
const A=Array(10).fill(0), e=[2,0,3,0,1,0,1,1,4];
const edge=(i,j)=>{A[i]|=1<<j;A[j]|=1<<i;};
for(let i=0;i<5;i++){edge(i,(i+1)%5);edge(i+5,(i+2)%5+5);edge(i,i+5);}
function conn(m){let s=m&-m,q=s;while(q){const b=q&-q;q^=b;const t=A[31-Math.clz32(b)]&m&~s;s|=t;q|=t;}return s===m;}
function trim(a){while(a.length&&a.at(-1)===0n)a.pop();return a;}
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function primitive(a){trim(a);if(!a.length)return a;let g=a.reduce(gcd,0n);if(a.at(-1)<0n)g=-g;return a.map(x=>x/g);}
function rem(a,b){a=a.slice();while(a.length>=b.length){let k=a.length-b.length,c=a.at(-1),d=b.at(-1);a=a.map(x=>x*d);for(let j=0;j<b.length;j++)a[k+j]-=c*b[j];a=primitive(a);}return a;}
function pgcd(a,b){while(b.length)[a,b]=[b,rem(a,b)];return primitive(a.slice());}
function mul(a,b){let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;}
function div(a,b){a=a.slice();let c=Array(a.length-b.length+1).fill(0n);while(a.length>=b.length){let k=a.length-b.length,d=a.at(-1);c[k]=d;for(let j=0;j<b.length;j++)a[k+j]-=d*b[j];trim(a);}if(a.length)throw Error("division");return c;}
let n=0,P=new Map();
for(let s=1;s<512;s++)if(conn(s)&&conn(1023^s)){
 n++;let w=Array(5).fill(0n);for(let i=0;i<9;i++)if((s>>i)&1)w[e[i]]++;
 trim(w);if(w.at(-1)!==1n)throw Error("nonmonic");P.set(w.join(),w);
}
let L=[1n];for(let w of P.values())L=mul(L,div(w,pgcd(L,w)));
for(let w of P.values())div(L,w);
if(n!==191||P.size!==65||L.length!==174||L[0]!==0n)throw Error("inconsistent replay");
```
