# The first prime for a Paley four-card torsion collision at every dyadic depth

2026-12-12. [Ramanujan's F73 example](https://github.com/eliottcassidy2000/math/commit/d7e1936e57525d38f9e3adcb61f159f6e57b79c9) shows that identical Paley four-point graphs and identical base trace can fail at rational 8-torsion. The failure can be delayed to **any** specified dyadic level. There is a prime-only arithmetic criterion for the first occurrence, and the fifth classical Fermat prime has an exact role at level 256.

## The sharp prime-order criterion

For r≥3 put B=2^r. Ask for two K4 cards in the Paley graph on F_p, for p prime, whose monic quartic elliptic curves have the same Frobenius polynomial, both have full rational B/2-torsion, and only one has full rational B-torsion. This is possible **if and only if**

    p ≡ 1 (mod B)
    and there is an integer s≥1 with (p+1−s B²)² ≤ 4p.     (1)

Necessity: full rational B-torsion requires B² to divide the point count and B to divide p−1 by the Weil pairing; the prime is odd and does not divide B. Hasse supplies the interval. Sufficiency: write M=sB² and A=p+1−M. The interval implies p≥(B−1)², and A≡2 mod B forces A≠0. Hence |A|<p, so the trace is ordinary. [Voloch's group classification](https://www.numdam.org/item/BSMF_1988__116_4_455_0/) gives two elliptic curves of trace A with groups

    C_(B/2) × C_(2M/B)       and       C_B × C_(M/B),

because the smaller invariant factors divide p−1 and the larger ones. These have exactly the announced torsion. Their Frobenius polynomials are both X²−AX+p; all extension traces agree.

Primes meeting (1) always exist: p≡1 (mod B²) works with trace 2. There are infinitely many such primes even by the elementary power-order argument: take an even multiple a of a proposed finite list and a prime divisor of a^(B²/2)+1. Its multiplicative order on a is B², and it is outside the list.

## Why both curves admit literal Paley K4 branch cards

Every curve in the construction has full rational 4-torsion, so its monic split cubic can be written Y²=∏_(i=1)^3 (X−e_i) with distinct rational roots. Every branch difference e_i−e_j is a square: halving a marked rational root point is exactly the condition that its two nonzero differences be squares (the [2-descent criterion used in Ramanujan's halving proof](https://github.com/eliottcassidy2000/math/commit/d7e1936e57525d38f9e3adcb61f159f6e57b79c9)). Here −1 is a square as well.

The number of poles b not a root with every b−e_i a nonzero square is

    #(eligible b) = (M−16)/8.

Indeed sum ∏_i(1+χ(b−e_i)). The linear terms vanish, each pair term sums to −1 by the usual split quadratic-character sum, and the triple term sums to −A. Subtract the three root contributions of 4 each, then divide by eight. Since M≥64, valid poles exist. At such a pole, the change z=1/(X−b) moves the four branch points to 0 and 1/(e_i−b). Their differences are squares, and the quartic leading coefficient ∏(b−e_i) is square, so rescaling Y gives the monic quartic without twisting the curve. Thus the group existence test actually gives the requested Paley graph cards, not merely abstract isogeny classes.

## The first interval and its Fermat gate

For s=1, write p=B²+tB+1 with integer t. Substitution in (1) is exactly t²≤4. The endpoints t=±2 are the composite squares (B±1)², leaving just

    B²−B+1,              B²+1,              B²+B+1.

The three entries are respectively Φ_6(2^r), Φ_4(2^r), Φ_3(2^r). The standard factorization of Φ_n(X^r) over divisors of r shows that primality requires, respectively, that r contain only primes 2 and 3, only prime 2, or only prime 3. This is a necessary condition, not a primality claim for the resulting sequence.

Exact first primes for r=3,…,11 are

    73, 241, 2017, 12097, 49409, 65537, 262657, 3148801, 12587009.

For r=8, the first prime really is the classical Fermat prime **65537**, because the smaller prime candidate in its first interval is 65281=97·673. Both curves then have trace 2 and 65,536 points. Literal Paley K4 cards are {0,58255,8192,32622} and {0,34696,4096,34953}. Both have 16,384 rational points killed by 128. The corresponding counts killed by 256 are 32,768 and 65,536, proving group types C128×C512 and C256×C256. For r=4, by contrast, 241 wins before the classical Fermat prime 257; the Fermat sequence is not asserted to give the next minimal field at every level.

The replay checks primality and Hasse for each candidate and uses literal point counts, square differences and repeated doubling to verify explicit cards at p=73,241,2017,65537. These are finite abelian Frobenius examples, not an analytic absolute shtuka.

```js

const prime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;};
function first(r){
 const B=2**r,Z=B*B;
 for(let p=(B-1)**2;;p+=B){
  const s=Math.max(1,Math.round((p+1)/Z)),A=p+1-s*Z;
  if(A*A<=4*p&&prime(p))return {r,B,p,s,A,M:s*Z};
 }
}
const mod=(x,p)=>(x%p+p)%p;
function witness(obj, filter=()=>true){
 const {p,r,M}=obj,Q=new Int8Array(p).fill(-1),inv=new Uint32Array(p);
 Q[0]=0;for(let y=1;y<p;y++)Q[y*y%p]=1;
 inv[1]=1;for(let x=2;x<p;x++)inv[x]=p-(Math.floor(p/x)*inv[p%x])%p;
 const out=[null,null];
 let tried=0;
 for(let l=2;l<p&&out.some(x=>!x);l++){
  if(Q[l]!==1||Q[mod(1-l,p)]!==1||!filter(l))continue;
  tried++;
  const f=x=>mod((x*(x-1)%p)*(x-l),p);
  let count=p+1;for(let x=0;x<p;x++)count+=Q[f(x)];
  if(count!==M)continue;
  const dbl=x=>{
   if(x<0||!f(x))return -1;
   const v=mod(3*x*x-2*(1+l)*x+l,p);
   return mod((v*v%p)*inv[4*f(x)%p]+1+l-2*x,p);
  };
  let d1=1,d2=1;
  for(let x=0;x<p;x++)if(Q[f(x)]>=0){
   let z=x;for(let j=0;j<r-1;j++)z=dbl(z);
   if(z<0)d1+=1+Q[f(x)];if(dbl(z)<0)d2+=1+Q[f(x)];
  }
  const key=d1===4**(r-1)&&d2===4**r?1:d1===4**(r-1)&&d2===2*4**(r-1)?0:-1;
  if(key<0||out[key])continue;
  let b=0;for(;b<p;b++)if(Q[b]===1&&Q[mod(b-1,p)]===1&&Q[mod(b-l,p)]===1)break;
  if(b===p)throw Error("no pole");
  const card=[0,inv[mod(-b,p)],inv[mod(1-b,p)],inv[mod(l-b,p)]];
  for(let i=0;i<4;i++)for(let j=0;j<i;j++)if(Q[mod(card[i]-card[j],p)]!==1)throw Error("not K4");
  let quartic=p+2;
  for(let x=0;x<p;x++)quartic+=Q[card.reduce((s,z)=>mod(s*(x-z),p),1)];
  if(quartic!==count)throw Error("wrong twist");
  out[key]={lambda:l,pole:b,card,d1,d2};
 }
 return {p,tried,out};
}
const rows=Array.from({length:9},(_,i)=>first(i+3));
console.log(rows);
for(const x of rows.filter(x=>x.p<3500))console.log(witness(x));

console.log(witness(first(8),l=>l===2||l===16561));

```
