# Program every asymptotically admissible large Collatz descent time in a strong +2 pair

Use the other [all-width strong Hamilton-count switch](https://github.com/eliottcassidy2000/math/commit/9903ebc071b04c87069f23bc2ed4547f6f5d3ce4):
```
H(w)=6*4^w+38*3^w-23*2^w-19,        H(w)+2 .
```
The two counts occur on strong tournaments related by the same interior triangle reversal at every positive width. For the shortcut Collatz map write tau(x) for the first iteration strictly below x.

**Theorem.** For every integer k>=4 put h=floor(k log_2 3)+1. There is an explicit odd residue class of widths modulo 2^(h-3) for which every w>=h gives
```
tau(H(w))=h,         tau(H(w)+2)=2 .
```
This hits *all* h>=7 that can occur as a fixed first-descent time for arbitrarily large Collatz starting integers. It does not claim a uniform wall or convergence for arbitrary starts.

## Exact width-to-prefix compiler

For any integer h>=4 and w>=h, H(w)=38*3^w-19 modulo 2^h. The powers of 3 modulo 2^(h-1) comprise exactly the odd residues that are 1 or 3 modulo 8. Indeed they lie in those two classes, and their period is 2^(h-3) (for j>=1, v2(3^(2^j)-1)=j+2, by repeated difference of squares). Thus the image of H(w) modulo 2^h is exactly the integers that are 3 or 15 modulo 16. Each such target has one width class modulo 2^(h-3); targets 15 modulo 16 use odd widths. This gives exact natural density 2^(-(h-3)) for the selected width class, not for all widths with the same stopping time.

To force k odd steps followed by e=h-k even steps, choose the starting residue
```
r = 2^k * inverse(3^k mod 2^e) - 1       (mod 2^h).
```
The first k steps are odd from r=-1 mod 2^k. After them the state is 3^k(x+1)/2^k-1, a multiple of 2^e by the inverse condition. For k>=4 the residue r is 15 mod 16, so the compiler supplies it. The partner starts at 1 mod 16 and its first two steps are odd then even; the second value (3x+1)/4 is strictly below its initial value x>1.

## Why the prescribed descent time is exact, and exhaustive in the fixed-time sense

The first k odd steps of H(w) strictly increase. Between k and h the difference from the starting x after step t is
```
((3^k-2^t)x + (3^k-2^k)) / 2^t.
```
It is positive up to h-1 because 3^k>2^(h-1), and negative at h because 3^k<2^h and x=H(w)>2^h for w>=h.

Conversely, suppose arbitrarily large starting integers first descend at the same fixed h>=7. The last step must be even. At least one of the finitely many length-h parity prefixes occurs along an unbounded subsequence. Write k for its odd-step count, so the coefficient of the starting integer in the affine iterate is 3^k/2^(h-1) just before the descent and 3^k/2^h just after. The nonnegative affine offset and unbounded starts force 2^(h-1)<3^k<2^h (equality is impossible for h>=7). Hence h belongs to the sequence above, and k>=4.

The smallest representative w>=h prescribed by the construction is less than h+2^(h-3). The stopping-time gap is unbounded but the required widths can be exponential in h. This is programmable finite parity in one fixed tournament family, not a claim of efficient realization of arbitrary Hamilton counts.

## Replay

Digits of the width exponent are lifted by toggling half the current period at each successive binary modulus. The modular compiler is checked through k=120, and literal orbits are replayed through the first eight parameter rows. Output [k,h,least w>=h in this prefix class]:
```
4,7,7; 5,8,33; 6,10,45; 7,12,501; 8,13,805; 9,15,325; 10,16,2053; 11,18,27781.
```

```js

function pow(a,n,m){let b=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)b=b*a%m;return b;}
const step=n=>n&1n?(3n*n+1n)/2n:n/2n;
function stopping(n,h){let x=n,j=0;for(;j<=h&&!(j&&x<n);j++)x=step(x);return j;}
const rows=[];
for(let k=4n;k<=120n;k++){
 const A=3n**k,h=BigInt(A.toString(2).length),e=h-k,L=1n<<(h-1n),period=L/4n;
 const y=pow(A,(1n<<(e-1n))-1n,1n<<e),r=(y<<k)-1n;
 const target=((r+19n)/2n)*pow(19n,L/2n-1n,L)%L;
 let w=1n;
 for(let b=1n<<(4n-1n),jump=2n;b<=L;b*=2n,jump*=2n){
   if(pow(3n,w,b)!==target%b)w+=jump/2n;
   if(pow(3n,w,b)!==target%b)throw Error('lift');
 }
 if(w>=period||pow(3n,w,L)!==target)throw Error('period');
 if(h<19n){
   let W=w;
   while(W<h)W+=period;
   const X=6n*4n**W+38n*3n**W-23n*2n**W-19n;
   if(stopping(X,Number(h))!==Number(h)||stopping(X+2n,2)!==2)throw Error('stopping');
   rows.push([k,h,W].map(String));
 }
}
console.log(rows);

```
