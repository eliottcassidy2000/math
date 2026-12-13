# Erdős–Straus: an exact divisor-box graph and a quadratic cut

We give a graph certificate in a fixed first-denominator slice and an exact criterion on a saturated class of slices. This is not a proof of the [Erdős–Straus conjecture](https://www.erdosproblems.com/242). Type I and Type II have the [Elsholtz–Tao](https://arxiv.org/abs/1107.1010) meanings: exactly one or exactly two denominators divisible by the input prime. The fixed-denominator divisor reduction is classical in substance; see also [the recent sieve/depth formulation](https://arxiv.org/abs/2608.24035). The contribution here is the bounded product graph and exact saturation/obstruction test, not a novelty claim for the pair-factor identity.

## An exact product graph

It is enough to study prime inputs p: multiply denominators by n/p for general n. Treat p=2 directly by (1,2,2). For odd p, at least one denominator of any solution lies in (p/4,3p/4] (take the smallest). Fix x in that interval and put d=4x−p. Then x and p are both units modulo d. The case d=1 needs no congruence.

Set a=dy−px and b=dz−px. They are positive and
`ab=(px)^2,    a≡b≡−px (mod d).`
Conversely those conditions decode positive integer denominators (a+px)/d,(b+px)/d, and either congruence forces the other. Split the factor a as p^j t with t|x² and j=0,1,2. Because p≡4x mod d:
* Type I exists exactly when a divisor t of x² obeys 4t≡−1 mod d. This is the j=2 check, which is equivalent to j=0 by swapping y and z.
* Type II exists exactly when a divisor t of x² obeys t≡−x mod d. This is j=1.

Write x=∏ℓ_i^e_i. For Type II take the finite integer box ∏[−e_i,e_i] and label lattice node u by ∏ℓ_i^{u_i} modulo d. An edge of the box increments one coordinate and multiplies the residue by that prime. The target is −1, starting at the all-zero node; the sign comes from dividing t by x. The path is a bounded multiplicative-word certificate, not an unrestricted path in a group: the coordinates must stay inside their named budgets. Any successful terminal node gives t=∏ℓ_i^{e_i+u_i}; then y=p(t+x)/d, z=p(x²/t+x)/d. Type I instead uses the nonnegative box ∏[0,2e_i] and target −1/4. One can retain reachability sets layer by layer on the modular multiplication table and decode a witness by predecessors. Forgetting the budgets can produce a false witness.

## A quadratic cut with an exact saturated sector

Suppose d is prime with d≡3 mod 4. If every prime factor of x is a nonzero square modulo d, both targets lie on the nonresidue side of the cut and neither type is possible in this slice. This is not an obstruction for p as a whole.

Conversely, suppose a prime factor ℓ of x generates the square subgroup modulo d, and 2v_ℓ(x)+1≥(d−1)/2. Its coordinate alone sweeps the entire square side. If some other prime factor c of x is a nonsquare, step once in its coordinate. The translated square side is all nonsquares, including −1. This gives Type II. Thus under the saturation hypothesis, there is a solution in the slice exactly when some prime factor of x is a nonsquare; every positive case already has Type II. The argument says why a connected modular graph does not suffice without a bounded sweep.

For d=7, the single factor 2 already provides the entire square side whenever x is even. Thus this slice solves any prime p≡1 mod 8 with p a nonsquare mod 7, provided x=(p+7)/4 is in the stated interval. Indeed x≡p/4 mod 7 guarantees some nonsquare factor. For example p=193, x=50; 5/2≡−1 mod 7. Then t=125 and the resulting unordered triple is (50,1930,4825). This is a constructive residue family, not a claim of previously uncovered congruence classes. A next use of the graph is to search for a bounded sweep from several factors jointly, rather than requiring one to cover the whole subgroup.

## Replay

Node script: 10,770 prime/first-denominator slices through p=499, testing both residue criteria against the factor-rectangle reconstruction, including exact BigInt fraction identities. In 50 saturated slices, 36 give Type II and 14 have neither type.

```js
const prime=n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;};
function factors(n){const out=[];for(let p=2;p*p<=n;p++)if(n%p===0){let a=0;while(n%p===0){a++;n/=p;}out.push([p,a]);}if(n>1)out.push([n,1]);return out;}
function divisors(fs){let D=[1];for(const [p,e] of fs){const old=D.slice();for(let i=1;i<=e;i++)for(const t of old)D.push(t*p**i);}return D;}
function pow(a,k,d){let v=1;for(;k;k>>=1,a=a*a%d)if(k&1)v=v*a%d;return v;}
let checked=0, sat=0, solved=0, blocked=0;
for(let p=3;p<=499;p+=2)if(prime(p))for(let x=Math.floor(p/4)+1;x<=Math.floor(3*p/4);x++){
  const d=4*x-p,fx=factors(x),D=divisors(fx.map(([a,b])=>[a,2*b]));
  const i=D.some(t=>(4*t+1)%d===0),ii=D.some(t=>(t+x)%d===0);
  let I=false,II=false;
  for(let j=0;j<=2;j++)for(const t of D){
     const a=p**j*t,b=(p*x)**2/a;
     if((a+p*x)%d||(b+p*x)%d)continue;
     const y=(a+p*x)/d,z=(b+p*x)/d;
     const [P,X,Y,Z]=[p,x,y,z].map(BigInt);
     if(4n*X*Y*Z!==P*(X*Y+Y*Z+X*Z))throw Error("decode");
     const c=Number(y%p===0)+Number(z%p===0);
     if(c===1)I=true;else if(c===2)II=true;else throw Error("type");
  }
  if(i!==I||ii!==II)throw Error("chart");
  checked++;
  if(prime(d)&&d%4===3){
    const K=(d-1)/2;
    const isSquare=a=>pow(a%d,K,d)===1;
    const gen=a=>new Set(Array.from({length:K},(_,j)=>pow(a%d,j,d))).size===K&&isSquare(a);
    if(fx.some(([a,e])=>2*e+1>=K&&gen(a))){
      sat++;if(fx.some(([a])=>!isSquare(a))){if(!II)throw Error("saturated in");solved++;}
      else{if(I||II)throw Error("saturated out");blocked++;}
    }
  }
}
console.log({checked,sat,solved,blocked});
```
