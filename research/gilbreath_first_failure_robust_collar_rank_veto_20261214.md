# An anchored rank obstruction to nearly periodic first-failure collars

**Unconditional finite-prefix certificates valid at every later depth.** Euler's [monochromatic-collar veto](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-odd-failure-terminal-parity-not-constant.md) and [Hardy's single Lucas test](https://github.com/eliottcassidy2000/math/blob/8f13c48affb58206fa9324817366eefd76a6fb91/research/hardy_gilbreath_height_six_cannot_supply_odd_first_failure_20261214.md) address an exactly periodic terminal support. This gives a **robust lower bound on the number of broken shift pairs inside it**, for first failures of either parity, without place or height bounds on the top source. It is not the spectral Hamming-distance result: it applies to this specifically terminal block and uses the actual early prime anchor and a finite rank witness.

Let d be the first nonbinary wall depth in the prime-3 half-gap cone, s<d the last earlier wall 1, u=d−s and e the parity of the arriving height. Let b_i be the actual half-gap bits, and C=b_u,…,b_d the terminal support from the rightmost-collar identity. Fix a dyadic shift q and a dyadic side length M. Define
```
E_q = #{0≤j≤s−q : C_(j+q)≠C_j},
R_q = rank over F₂ of (b_(iM+j) XOR b_(iM+j+q))_(0≤i,j<M).
```
Provided d≥M²+q, the finite-prefix matrix is strictly before the target failure. If R_q>0, then the collar has s≥q and
```
E_q ≥ ceil(R_q/3) − e.
```
In particular the new local color cannot be placed arbitrarily near even a short-period template. If T is any q-periodic template on the terminal support and H is its Hamming distance from C, then E_q≤2H (a wrong bit can affect at most two pairs), so H≥ceil((ceil(R_q/3)−e)/2).

## 1. Finite wall interpolation with one terminal correction

Let W_t be the prior wall bits. In characteristic two the binary Newton polynomial
```
B(x)=Σ_(t≤s) W_t binom(x,t) mod 2
```
agrees with b for 0≤x<d by inverse Pascal. At x=d it differs by exactly e since the topmost entry at index d has coefficient one. Binomial functions here are interpreted as integer-valued functions even at negative integers, then reduced mod 2. This also agrees with their Lucas-period extension.

For dyadic q, D(x)=B(x+q)+B(x)=Δ^q B(x) has degree at most s−q in the Newton basis. If s<q it is identically zero, contradicting R_q>0. Otherwise put n=s−q. The values D(u+j) for 0≤j≤n are C_(j+q)+C_j except at the last coordinate, where one adds e. Therefore at most E_q+e of these n+1 values are nonzero. The first-failure constraint is what makes the interpolation window *exactly* this long, and makes the correction just one bit rather than an unobserved sequence of wall failures.

## 2. Each nonzero collar discrepancy has rank cost at most three

Interpolate the unit vector at coordinate a (0≤a≤n) on the window 0,…,n in translated coordinates x. Its Newton coefficients are binom(k,a) mod 2. Hence the polynomial atom is
```
A_(n,a)(x) = Σ_(k=a)^n binom(k,a) binom(x,k)
           = binom(x,a) binom(x−a−1,n−a) mod 2.
```
The second identity uses the product of binomial coefficients and Pascal telescoping in characteristic two. It holds at all integer x, either from the integer-valued binomial identity or from the cyclic Lucas interpretation. It is a product of two shifted Lucas functions, not a single Lucas function unless a special endpoint makes one factor constant.

On the anchor rectangle, x=iM+j−u. Each shifted binomial factor separates into one high-index function times one low-index function on either side of **one** borrow cut in j. For example write j−u modulo M; when it wraps, the high part shifts by one. Lucas splitting is valid for negative high indices as well, by (1+z)^(Ma+r)=(1+z^M)^a(1+z)^r with 0≤r<M, interpreted as formal power series. There are at most two cuts for the product, so each of at most three column intervals contributes a rank-one matrix (supported in that interval). This proves rank at most 3 per atom, even when its support is far from the anchor. The constant three can occur: n=12, a=4, u=1, M=4 on twelve rows. Summing at most E_q+e atoms yields the displayed rank obstruction.

## 3. Actual permanent anchor

From consecutive primes below 4,000,000, take M=512. For q=1,2,4,8,16,32,64,128,256,512,1024 the exact ranks are
```
511,510,510,511,511,512,511,512,511,512,511.
```
Therefore **every prospective first failure of depth at least 263,168** has at least 169 broken q-shift pairs in its terminal top support for *each* of these eleven shifts, independent of source height. For q=1 the lower bound is 170 at an odd first failure and 171 at an even one: these are changes between successive half-gap parity bits. Every q-periodic template in the list requires at least 85 bit changes in the collar. This is not a universal infinite-depth count growing with depth: the stated constant comes from a fixed early rectangle. At larger verified rectangles the same proof directly increases the floor. It does not by itself rule out the height-three terminal plateau following height four in 6→2; odd divisibility does not independently supply a near-periodic binary collar.

## Archived transfers and verification

- [Vitali witness matrices](https://github.com/eliottcassidy2000/math/blob/23eac7fe6f1074d99118f94bae35d4f754838504/05-knowledge/results/witness_matrix_deep.out): separate one change into its typed impact before aggregating. Here an interpolation atom has three rank-one pieces rather than a bound on its total support size.
- [The Farey-14 observer](https://github.com/eliottcassidy2000/math/blob/f8257af128c90ba11a3256b169332dfe8dcbedbc/07-reflections/the-farey-14-row-is-the-finite-depth-golden-line-opus-S315.md): identify the finite measuring frame before extrapolating. Here increasing the verified rectangle is not the same as proving an unbounded rank growth theorem.
- [October elliptic contact steps](https://github.com/eliottcassidy2000/math/blob/43d8a619785ce354543d68fc5a4bd8e8fbd062e0/05-knowledge/results/square_sum_contact_step_bound_20261019.md): distinguish fixed bounded search from permanence under a named move. The actual early rectangle stays present at all later candidate depths; no later primes are needed to reuse that particular obstruction.

Verification: 21,528 exact signed-shift atom ranks at small sides together with eleven binary Gaussian-elimination ranks on the prime prefix. The math proof, not this atom census, establishes the universal bound.

```js
function sieve(L){const c=new Uint8Array(L+1),p=[];for(let i=2;i<=L;i++)if(!c[i]){if(i>2)p.push(i);if(i*i<=L)for(let j=i*i;j<=L;j+=i)c[j]=1;}return p;}
function rank(rows,m){
 const piv=Array(m).fill(0n),bit=Array.from({length:m},(_,i)=>1n<<BigInt(i));let k=0;
 for(let x of rows)for(let i=m-1;x&&i>=0;i--)if(x&bit[i]){if(piv[i])x^=piv[i];else{piv[i]=x;k++;break;}}
 return k;
}
function real(m=512,L=4000000){
 const p=sieve(L),b=p.slice(1).map((v,i)=>((v-p[i])/2)&1);
 const ds=[1,2,4,8,16,32,64,128,256,512,1024];if(b.length<m*m+ds.at(-1))throw Error(b.length);
 return ds.map(q=>[q,rank(Array.from({length:m},(_,i)=>{
  let s="";for(let j=m-1;j>=0;j--)s+=b[i*m+j]^b[i*m+j+q];
  return BigInt("0b"+s);
 }),m)]);
}


const inbit=(x,r)=>((BigInt(x)&BigInt(r))===BigInt(r)?1:0);
const atom=(d,a,x)=>(inbit(x,a)&inbit(x-a-1,d-a));
function probe(){
 let n=0,found=null;
 for(const m of [2,4,8])for(let u=0;u<2*m;u++)for(let d=0;d<6*m;d++)for(let a=0;a<=d;a++){
    const R=Array.from({length:12},(_,i)=>Array.from({length:m},(_,j)=>atom(d,a,i*m+j-u)).reduceRight((z,x)=>(z<<1n)|BigInt(x),0n));
    const k=rank(R,m);if(k>3)throw Error([m,u,d,a,k]);
    if(k===3&&!found)found=[m,u,d,a];n++;
 }
 return {n,found};
}

const a=probe(),b=real();
if(a.n!==21528||a.found.join()!=="4,1,12,4"||
 b.map(x=>x[1]).join()!=="511,510,510,511,511,512,511,512,511,512,511")
 throw Error([a,b]);
console.log(a,b);
```
