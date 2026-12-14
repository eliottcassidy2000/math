# One polynomial-size lift separates the spectral clock from the dyadic clock

The [nested Chan–Pak/Collatz towers](https://github.com/eliottcassidy2000/math/commit/7846f0b71e2de450c983398645b81aae22960455) grow the exact spectral vanishing order by two per four-block substitution. Repeating k times costs 4^k copies in the marked core. If a later spectral discrepancy is sufficient, there is a single **O(k² log(k+2))**-block lift, retaining all old vertices and the exact dyadic valuation of the Hamiltonian-count gap. The [same-address atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) motivates preserving the dyadic mark even when the spectral mark is deliberately made harder to read.

## Small-coefficient mirror multiplier

Take ℓ=ceil(log₂(2k+2)) and L=16(k+1)²ℓ. For each subset of the L positive odd numbers a_i=2L−1−2i (0≤i<L), record its k even moments of degrees 0,2,…,2k−2. There are at most
```
∏_{j=0}^{k−1} [1+L(2L)^(2j)]
```
possible moment lists. Its base-two logarithm is at most k+k² log₂(2L)<L: for k≥1, log₂(2L)≤8ℓ. Thus two different subsets yield the same moments.

Let d_i in {−1,0,1} be the difference of their indicators. The nonzero palindromic polynomial
```
B(q)= Σ_i d_i (q^i + q^(2L−1−i))
```
vanishes at q=1 to order at least 2k. To check ordinary multiplicity, substitute q=exp(t) and remove exp((2L−1)t/2). The result is 2Σ_i d_i cosh(a_i t/2), whose coefficients through t^(2k−1) vanish. Trim equal zero margins from the coefficient word and normalize the first coefficient to +1. This only multiplies by a sign and a power of q, preserving the root at 1. The resulting polynomial still has a palindromic word of length at most 2L, with constant coefficient +1. In particular B(2^n) is odd for any n≥1.

## A literal induced lift

Let the current contact word x have length n. Define P_x(q)=Σ_i (x_i−x_{n−1−i}) q^i. Replace each coefficient of the palindrome B by a same-length word: +1 becomes x, −1 its bitwise complement, and 0 becomes n zeros. Concatenate these words to get y. Since B is palindromic, mirroring the new contact word pairs equal coefficient blocks, giving the exact identity
```
P_y(q)=P_x(q) B(q^n).
```
The old x is the first block, with all its vertices and newcomer contacts unchanged in both nested towers. Multiplicity at 1 rises by at least 2k since q↦q^n has nonzero derivative there. If P_x(0)=0, as it is after the paired zero-padding in the original tower, the Hamiltonian gap is −P_x(2), and the new gap differs from it by the odd factor B(2^n). The exact dyadic valuation survives. Additional paired padding and common ordinal-join tuning still work as before. Thus one can impose any spectral **lower bound** per stage at polynomial block cost without losing control of the shared shortcut parity prefix and its next-bit split.

This result does not guarantee the *exact* designated spectral degree at the smaller cost. The simple four-block lift still gives that option. Neither construction concerns Collatz convergence, nor the rate at which a sustainable infinite orbit would descend.

## Replay

For k=1,2,3 the subset collision is already found with 2,6,12 positive sites. On the same marked length-four initial word the new lengths are 16,48,96 rather than 16,64,256. The replay checks the polynomial multiplicity and the dyadic gap independently from integer Hamiltonian counts.
```js
const got=(()=>{
function bank(k,max){
 for(let L=1;L<=max;L++){
  const W=Array.from({length:L},(_,i)=>Array.from({length:k},(_,j)=>(2*L-1-2*i)**(2*j)));
  const seen=new Map();
  for(let m=0;m<1<<L;m++){
   const v=Array(k).fill(0);for(let i=0;i<L;i++)if(m>>i&1)for(let j=0;j<k;j++)v[j]+=W[i][j];
   const s=v.join(",");
   if(seen.has(s)){
    const p=seen.get(s),a=Array.from({length:L},(_,i)=>(m>>i&1)-(p>>i&1));
    const b=[...a,...a.slice().reverse()];while(!b[0]){b.shift();b.pop();}
    return [L,b.map(x=>x*b[0])];
   }seen.set(s,m);
  }
 }
}
function H(x){let W=0n,H=1n,last=0;for(const c of x){if(!c)H+=W+BigInt(last);W=2n*W+BigInt(c);last=c;}return H;}
function C(n,k){if(k>n)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;}
function order(b){for(let k=0;k<b.length;k++)if(b.reduce((s,a,i)=>s+BigInt(a)*C(i,k),0n))return k;throw Error("zero");}
const out=[];
for(let k=1;k<=3;k++){
 const [L,b]=bank(k,16),x=[0,1,0,0],y=b.flatMap(c=>x.map(d=>!c?0:c===1?d:1-d));
 const mirror=a=>a.slice().reverse(),P=a=>a.map((x,i)=>x-a[a.length-1-i]);
 if(y.slice(0,4).join()!==x.join()||order(P(y))<order(P(x))+2*k||
    (H(y)-H(mirror(y)))%(2n**2n)!==2n||
    (H(x)-H(mirror(x)))%(2n**2n)!==2n)throw Error("clock");
 out.push([k,L,b.join(","),y.length,order(P(y))]);
}
return out;

})();
console.log(got);
if(got.map(row=>row[3]).join()!=="16,48,96")throw Error("replay mismatch");
```
