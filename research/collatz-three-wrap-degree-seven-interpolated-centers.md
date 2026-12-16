# Preserve the eight three-wrap centers with a degree-seven common root

The [eight-center bank](https://github.com/eliottcassidy2000/math/blob/d9cfa90678687c4d1dc3b652352ac17786b641b2/research/ramanujan_collatz_three_wrap_eight_shared_centers.md) on the original rooted layout gives both rails a square of radius O(M^(7/8)) via eight independent growing primes. Without changing any centers or their support, a common polynomial root reduces the radius to **O(M^(6/7))** on infinitely many actual roots on each rail. It uses the same three-wrap cap P<4M, with no change to the raw parity decoder. It neither proves that exponent optimal nor proves Collatz descent.

## The arithmetic gluing lemma

Take an even number n>=2 of distinct rational centers C_i and any fixed integral root progression r mod L. There exists a rational polynomial f of degree exactly n-1 and an infinite integral progression for its parameter t, taken in one direction, such that f(t) is unbounded positive in the given root progression and each affine product P_i(t)=u_i(f(t)+C_i) from any finite list of fixed positive rational slopes, **if integral along the progression**, has a factorization with sides O(f(t)^(1/(n-1))) and O(f(t)^(1-1/(n-1))). For n=2 the first exponent is 1 and the second 0, so the joint bound is the larger exponent.

Let S contain the primes dividing L or the denominators of the C_i. Choose distinct integers e_3,...,e_n that are p-adic units for all p in S. Fix e_1=0 and take e_2=A tending to zero p-adically for all p in S (for example highly divisible powers of their product times a fixed integer, of unbounded ordinary size). Use Lagrange interpolation at these n marked sites with f(e_i)=-C_i. Put
```
y = (r+C_1)/(C_1-C_2),    u = A y.
```
Choose A to make u integral. For every p in S the first two Lagrange basis values at u tend to 1-y and y, and all other basis values tend to zero: the latter have the factors u(u-A), with the rest of the denominator bounded p-adically as A tends to zero. Thus f(u) tends p-adically to -C_1(1-y)-C_2 y=r. Choose A sufficiently divisible so that f(u)-r belongs to L Z_p at each p in S. In the leading coefficient, the terms from 0 and A have joint leading pole (C_1-C_2)/(A product(-e_j)), while the remaining terms are bounded p-adically at any one chosen prime. This ensures the top coefficient is nonzero for sufficiently divisible A. If S was empty, adjoin any prime and impose the same condition.

Now fix f. For the finitely many other primes dividing a common coefficient denominator choose t close to 0, so f(t) is p-integral since f(0)=-C_1 already is. At primes in S choose t close to u. These finitely many constraints are integer congruences on t, hence have a common progression by CRT. At all other primes integrality is automatic. The polynomial has odd degree n-1, hence grows to positive infinity on one end of this progression.

For a fixed product in the i-th center, choose an integer D clearing the coefficients of P_i(t)/(t-e_i). Then `(t-e_i) | D P_i(t)` on integral t. Therefore `|t-e_i|/gcd(t-e_i,D)` is an actual positive integer divisor of P_i(t) for large |t|. It has size Theta(|t|) while its cofactor is O(|t|^(n-2)). This step is what transfers rational polynomial gluing to *integer table cells*; the formal linear factor itself need not divide the integer product before removal of its fixed denominator.

## Apply without changing the board

Take the eight centers per rail from the linked bank and L=371712, r=223017 or 148683. Its products are integral throughout these progressions, have exactly the same three or more parity differences per scale, and stay below 4M. Different-scale certificates from that bank already have square-root size. With n=8 both interpolation factors are eventually below each table order. Physical cells with different products are distinct, and the broad diagonal products can avoid the finitely many narrow products. As before, the 20 raw words therefore have pairwise distance at least 3. Small constants are not claimed.

For a cross-topic mechanism, compare the [Mordell marked prefix](https://github.com/eliottcassidy2000/absolute-shtuka/blob/306814af3b2d5ed7630a984f5edc3b2681604986/sources/mordell-prefix-integral-transport-exact-prime-power-fibers.md): the key is to retain the named integral parameter under all local comparisons, not to multiply separate existential costs. Here the two coalescing sites impose one linear relation on the same root before any prime factors are assigned. This is an interpolation lemma, not an arithmetic height bound for the shtuka model.

## Exact replay on both rails
```js

const abs=x=>x<0n?-x:x,g=(a,b)=>b?g(b,a%b):abs(a),l=(a,b)=>abs(a/g(a,b)*b), mod=(a,b)=>(a%b+b)%b;
function inv(a,m){let b=m,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y];}if(a!==1n&&a!==-1n)throw Error("inverse");return mod(x*a,m);}
const R=371712n,C=[[[8n,1n],[190n,21n],[241n,26n],[83n,9n],[343n,36n],[139n,16n],[153n,26n],[731n,112n]],[[4n,1n],[62n,21n],[71n,26n],[25n,9n],[89n,36n],[53n,16n],[27n,26n],[129n,112n]]],T=[[1n,1n,0n],[21n,11n,102n],[26n,11n,153n],[27n,22n,51n],[126n,121n,51n],[156n,121n,357n],[216n,121n,969n],[336n,121n,2193n],[16n,11n,51n],[36n,11n,255n]];
for(let rail=0;rail<2;rail++){
 const c=C[rail],r=rail?148683n:223017n, S=c.reduce((a,z)=>l(a,z[1]),R);
 const [a1,b1]=c[0],[a2,b2]=c[1],Y=(r*b1+a1)*b2,Z=a1*b2-a2*b1;
 for(let k=1;k<20;k++){
  const A=abs(Z)*S**BigInt(k), nodes=[0n,A,...Array.from({length:6},(_,j)=>1n+S*BigInt(j+1))],u=A*Y/Z;
  const den=nodes.map((x,i)=>nodes.reduce((p,y,j)=>i===j?p:p*(x-y),c[i][1])), D=den.reduce(l,1n), E=R*D;
  let H=1n,a=E;while(g(a,S)>1n){let d=g(a,S);H*=d;a/=d}const v=u+H*mod(-u*inv(H,a),a),evalN=x=>nodes.reduce((sum,_,i)=>sum-c[i][0]*(D/den[i])*nodes.reduce((p,y,j)=>i===j?p:p*(x-y),1n),0n);
  if(mod(evalN(v)-r*D,E)!==0n)continue;
  const lead=den.reduce((z,b,i)=>z-c[i][0]*(D/b),0n);if(!lead)throw Error("degree");
  const t=v+(lead>0n?1n:-1n)*10n*E,M=evalN(t)/D;
  const orders=T.map(([a,b,d])=>{if(rail)d=12n*(a-b)-d;const x=a*M+d;if(x%b)throw Error("noninteger");return x/b;});
  const cover=Array(10).fill(0);
  for(let j=1n;j<=3n;j++)T.forEach(([a,b,d],i)=>{if(rail)d=12n*(a-b)-d;
   for(let h=0n;h<12n*j;h++) {const P=j*orders[i]+h;if(P>=4n*M)continue;
    let n=c.findIndex(([f,e])=>e*(j*d+b*h)===f*j*a);if(n<0)continue;
    let x=abs(t-nodes[n]),F=b*D,x1=x/g(x,F);if(P%x1||x1>=M||P/x1>=M||((P%orders[i])%2n)===((P%(orders[i]+12n))%2n))throw Error("physical");
    cover[i]++;
   }
  });
  if(cover.some(x=>x<3))throw Error("coverage");
  console.log(JSON.stringify({rail,k,rootDigits:String(M).length,cover}));break;
 }
}
```
