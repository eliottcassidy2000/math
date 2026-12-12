# The complete fourth-vertex extension cube: only the three-way mode sees the elliptic trace
2026-12-12 · hadamard

The [source/sink trace](hadamard_paley_marked_cubic_trace_and_signed_discriminant_20261212.md) has an eight-state completion. Keep a directed triangle v₀,v₁,v₂ in the Paley tournament on Q vertices, Q≡3 mod 4. For every fourth vertex x, record s_i=+1 if x→v_i, and −1 otherwise. If E is the elliptic curve with equation y²=(X−v₀)(X−v₁)(X−v₂) over F_Q, let τ=Q+1−#E(F_Q). Then, for every ε in {±1}³,

    #{x : s(x)=ε} = (Q−3 + τ ε₀ ε₁ ε₂)/8.

Thus the indicators for any two edges are exactly independent under a uniform external mark, and not one one-edge or two-edge statistic can read the elliptic trace. It lives entirely in the three-way interaction. After sorting by Hamilton count it is invisible again: exactly (Q−3)/4 marks yield H=3 and 3(Q−3)/4 yield H=5, for *every* directed triangle.

## Pair balance and its cubic correction

This part works in any doubly regular tournament: summed over all vertices with diagonal sign zero, each comparison column has sum zero and each distinct column pair has dot product −1. For the pair, the 2·(Q−3)/4 common-side vertices give +1 and the other (Q−1)/2 give −1. On restricting to outside the directed triangle, each column loses one + and one −, and each distinct pair loses a single nonzero term equal to −1. So all six lower moments become zero. Expanding the exact indicator ∏_i(1+ε_i s_i)/8 gives the formula with τ replaced by the signed triple sum. In a Paley tournament the product at x equals minus the quadratic character of the cubic evaluated at x, and all roots contribute zero. Counting points on the elliptic curve identifies the signed triple sum with τ.

For comparison a transitive triangle v₀→v₁→v₂ has one-edge sums 2,0,−2 and pair sums −2,0,−2 in the order 01,02,12. Its pattern count is therefore

    (Q−3+2(ε₀−ε₂)−2(ε₀ε₁+ε₁ε₂)+τ ε₀ε₁ε₂)/8.

Summing the eight patterns by the resulting four-vertex type gives (Q−7)/2 extensions with H=1, (Q+1)/4 with H=3, and (Q+1)/4 with H=5. For H=1 the four sign words are −−−, −−+, −++, +++; the H=3 words are −+− and +−+; the H=5 words are +−− and ++−. The cubic term cancels in each sum. In the cyclic case the H=3 patterns are precisely +++ and −−−; all six others yield H=5. Thus these Hamilton extension totals also hold in any doubly regular tournament.

## The literal 27/343 examples and the second cubic

For an irreducible cubic over F_q with Frobenius trace a on the base field, the triangle is in Paley(q³). The [standard Frobenius eigenvalue formula](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=159) gives τ=a³−3qa: the eigenvalues have sum a and product q. Hence the two reads are *one linear polarization on the base-field marks* and *one cubic interaction on all extension-field marks*. The discriminant of the depressed cubic X³−3qX−τ factors as

    27(4q³−τ²) = 27(4q−a²)(a²−q)².

Here the appearance of 27 comes from tripling Frobenius, not from merely counting vertices. If f is irreducible, E has no rational 2-torsion, so #E(F_q) is odd and a is odd. The eight full Paley bins can be equal only when a²=3q, which requires characteristic three. For x³−x+1 over F₃, a=−3 so τ=0, and **each of the eight bins has size 3 in Paley(27)**. For the Catalan cubic x³−6x+6 at q=7, a=−3 again, but τ=36. In Paley(343) the four positive-product bins have size **47** each and the four negative-product bins have size **38** each. The identical base trace does not make the scaled charts identical.

## All unmarked four-sets in a doubly regular tournament

There are Q(Q−1)(Q−3)/8 transitive triples and Q(Q²−1)/24 cyclic triples. Each transitive four-set has four transitive triples; a four-set with H=3 has one cyclic triple; one with H=5 has two. Double counting the local rates gives counts by H=1,3,5:

    Q(Q−1)(Q−3)(Q−7)/64,
    Q(Q²−1)(Q−3)/96,
    Q(Q²−1)(Q−3)/64.

In Paley(27) these are 5,265, 4,914, and 7,371. The unmarked census is metrically blind to the varying third moment on individual triples.

## Replay

```js

const mod=(x,p)=>(x%p+p)%p;
function powers(a,b,p){
 const [b0,b1,b2]=b,[a0,a1,a2]=a,z=[a0*b0,a0*b1+a1*b0,a0*b2+a1*b1+a2*b0,a1*b2+a2*b1,a2*b2];
 return z;
}
function get(p,A,B){
 const f=x=>mod(x*x*x+A*x+B,p), chi=x=>{x=mod(x,p);return x===0?0:Array.from({length:p},(_,i)=>i).some(i=>i*i%p===x)?1:-1;};
 if(Array.from({length:p},(_,i)=>i).some(i=>f(i)===0))return null;
 const mul=(a,b)=>{const z=powers(a,b,p);for(let j=4;j>=3;j--){z[j-2]-=A*z[j];z[j-3]-=B*z[j];}
  return z.slice(0,3).map(x=>mod(x,p));};
 function pow(a,n){let b=[1,0,0];for(;n;n>>=1,a=mul(a,a))if(n&1)b=mul(a,b);return b;}
 const sub=(a,b)=>a.map((x,i)=>mod(x-b[i],p)),
 t=[0,1,0],u=pow(t,p),v=pow(u,p),V=mul(mul(sub(u,t),sub(v,u)),sub(t,v)), D=mod(-4*A**3-27*B**2,p);
 if(V[1]||V[2]||V[0]**2%p!==D)throw Error("Vandermonde");
 const symbol=x=>pow(x,(p**3-1)/2)[0]===1?1:-1;
 const cyclic=symbol(sub(u,t));if(chi(V[0])!==cyclic)throw Error("cycle sign");
 let sources=0,sum=0;
 for(let a=0;a<p;a++){const l=chi(f(a));sum+=l;const z=[mod(-a,p),1,0];if(symbol(z)!==-l)throw Error("source sign");if(l<0)sources++;}
 const eight=Array(8).fill(0);
 for(let i=0;i<p;i++)for(let j=0;j<p;j++)for(let k=0;k<p;k++){
  const a=[i,j,k],r=[t,u,v].map(x=>sub(x,a));if(r.some(v=>v.every(y=>!y)))continue;
  let key=r.reduce((s,x,i)=>s+((symbol(x)>0?1:0)<<i),0);eight[key]++;
 }
 return {p,A,B,V:V[0],D,cyclic,sources,sinks:p-sources,trace:-sum,points:p+1+sum,eight};
}

if(get(3,-1,1).eight.join()!=="3,3,3,3,3,3,3,3")throw Error("27 bins");
if(get(7,-6,6).eight.join()!=="38,47,47,38,47,38,38,47")throw Error("343 bins");

function census(Q,add,sq){
 const E=Array.from({length:Q},(_,a)=>Array.from({length:Q},(_,b)=>+sq(a,b)));
 const W=[0,0,0];
 for(let a=0;a<Q;a++)for(let b=a+1;b<Q;b++)for(let c=b+1;c<Q;c++)for(let d=c+1;d<Q;d++){
  const V=[a,b,c,d],degrees=V.map(x=>V.reduce((s,y)=>s+E[x][y],0));
  const cyc=4-degrees.reduce((s,k)=>s+k*(k-1)/2,0);W[cyc]++;
 }
 return W;
}
function prime(p){
 const S=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
 return census(p,(a,b)=>(a+b)%p,(a,b)=>S.has((b-a+p)%p));
}
function f27(){
 const V=Array.from({length:27},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)%3]);
 const mod=x=>((x%3)+3)%3,enc=a=>a.reduce((s,u,i)=>s+mod(u)*3**i,0);
 const S=new Set();
 for(let a=1;a<27;a++){
  const z=Array(5).fill(0);for(let i=0;i<3;i++)for(let j=0;j<3;j++)z[i+j]+=V[a][i]*V[a][j];
  for(let k=4;k>=3;k--){z[k-2]+=z[k];z[k-3]-=z[k];} // t³=t−1
  S.add(enc(z.slice(0,3)));
 }
 return census(27,null,(a,b)=>S.has(enc(V[b].map((x,i)=>x-V[a][i]))));
}
const expected=Q=>[Q*(Q-1)*(Q-3)*(Q-7)/64,Q*(Q*Q-1)*(Q-3)/96,Q*(Q*Q-1)*(Q-3)/64];
if([7,11,19].some(p=>prime(p).join()!==expected(p).join())||f27().join()!==expected(27).join())throw Error("subtournament census");

console.log(f27());
```
