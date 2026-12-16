# A sparse multitime Gilbreath filter kills the entire first comparison slab

The [three-read half-time identity](https://github.com/eliottcassidy2000/abstract-structures/blob/ca0a31cc15a3e33885d05b1a70cf090527b16419/abstract-concepts/moore57-support90-cross-packet-hidden-trade-41-and-gilbreath-carry.md) cancels early comparison flags modulo 4. [Weil's Kummer budget](https://github.com/eliottcassidy2000/math/blob/4de46c89241d33d92e3065c53ee084587447f88f/research/weil-gilbreath-half-time-carry-exact-kummer-read-budget.md) raises the precision while keeping one intermediate time. Raising the number of times instead gives a different sparse observable that cancels the full first slab at every dyadic precision. There is no height estimate or proof of Gilbreath here.

Let x_t be the absolute-difference rows on any finite or infinite nonnegative integer tape, with E the forward shift, D=E−1, and e_t(i)=max(0,x_t(i)−x_t(i+1)). Exactly x_{t+1}=D x_t+2e_t. Fix a power of two h>=2, put L=D^h, S=1+E^h, and let U_a=x_{(a+1)h}−L x_{ah}, an even, late comparison slab. For r>=1 define the multitime observable
```
F_r = sum_{j=0}^r (-1)^j binom(r,j) S^(r-j) x_((j+1)h).
```
It uses at most (r+1)(r+2)/2 named cells at a position i, and extends the depth to (r+1)h. In particular
```
F_2(i) = x_h(i)+2x_h(i+h)+x_h(i+2h)
       − 2x_(2h)(i)−2x_(2h)(i+h)+x_(3h)(i).
```
Six reads cancel the entire first h rows of early comparisons in this residue modulo 8. They need not cancel the later comparisons.

## Exact coefficient, and the surviving marked seed

Put R=S−L. Expanding the time recurrence gives
```
F_r = R^r x_h + sum_{a=1}^r P_(r,a) U_a,
P_(r,a) = sum_{j=a}^r (-1)^j binom(r,j) S^(r-j) L^(j-a).
```
This is an operator identity with no assumptions on the comparisons. Since R is even, the first-slab part of x_h (which is even) vanishes in F_r modulo 2^(r+1). The identity D^h = 1+E^h+2E^(h/2) mod 4 is immediate for h=2, and squaring advances to the next power of two: the 2E^h term from squaring 1+E^h is the only new mod-four term. Therefore R/2 is E^(h/2) modulo 2. Precisely,
```
F_r − sum P_(r,a)U_a
  = 2^r E^(rh/2)(1+E^h)x_0       (mod 2^(r+1)).
```
In particular, after supplying the late slabs, one divides by 2^r and reads the sum of only the two seed bits at offsets rh/2 and rh/2+h. For the normalized consecutive odd-prime gaps these are parities of the two indicated actual half-gaps, not independent seed choices. The coefficients of any surviving late-slab contribution modulo 2 after its inherent factor of two is stripped are
```
P_(r,a) = S^(r-a) binom(r−1,a−1)    (mod 2),
```
by the alternating binomial tail and S=L modulo 2. This identifies which late slabs are absent at the lowest digit, rather than interpreting all late flags as freely prescribed.

The tradeoff with a single middle time is extra depth, not a claimed improvement at identical aperture. None of these reads bounds the integer leading wall or its late flags.

## Replay on actual primes

The following checks 64,476 observed windows from consecutive odd primes below 25,000, for h=2,4,8,16,32,64 and r=1,2,3,4. It holds the actual late corrections fixed and deletes the early corrections from the signed recurrence; this is a replay of the cancellation identity, not a claim that the altered recurrence is another absolute-difference array.

```js
const p=[];const max=25000,prime=Array(max).fill(true);prime[0]=prime[1]=false;
for(let i=2;i<max;i++)if(prime[i]){p.push(i);if(i*i<max)for(let j=i*i;j<max;j+=i)prime[j]=false;}
const x=p.slice(1,-1).map((q,i)=>(p[i+2]-q)/2);
const bin=(n,k)=>{let z=1;for(let j=1;j<=k;j++)z=z*(n+1-j)/j;return z;};
const mod=(x,m)=>((x%m)+m)%m;
let count=0;
for(const h of [2,4,8,16,32,64])for(const r of [1,2,3,4]){
 const n=h*(r+1), m=2**(r+1);
 const rows=[x];const u=[x];
 for(let i=0;i<n;i++){rows.push(rows[i].slice(1).map((b,j)=>Math.abs(b-rows[i][j]))); u.push(u[i].slice(1).map((b,j)=>mod(b-u[i][j]+(i>=h?2*Math.max(0,rows[i][j]-rows[i][j+1]):0),m)));}
 for(let i=0;i<rows[n].length;i++){
  let A=0,B=0;
  for(let j=0;j<=r;j++)for(let k=0;k<=r-j;k++){
   const f=(-1)**j*bin(r,j)*bin(r-j,k);
   A+=f*rows[(j+1)*h][i+h*k]; B+=f*u[(j+1)*h][i+h*k];
  }
  if(mod(A-B,m)!==0)throw Error(JSON.stringify({h,r,i})); count++;
 }
}
return count;
```
