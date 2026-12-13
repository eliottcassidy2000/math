# Optimizing the shift lowers the single-cell Selfridge ring from 1260 to 252

Start with the [one-cell recurrence atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/one-cell-circulant-recurrence-and-rule90-readout.md), the [unshifted autonomous minimum](https://github.com/eliottcassidy2000/math/commit/0d7d7718078b0f9dd50a3f50e0ef64c700236609), and the [one-cell shifting obstruction](https://github.com/eliottcassidy2000/math/commit/6248164995c4892db8f756c79f07fb75fa98de5e). Allow any fixed shift a in the update, so the eigenvalue function of a spatial root is f_a(x)=x^a(x+x^−1). Among these shifted rules:

- The smallest cyclic ring admitting an autonomous state of period exactly 36 has **84 cells**, e.g. shift 4.
- The smallest ring on which one cell can output **even one** of the 144 valid Selfridge parity words has **252 cells**, e.g. shift 14. At this optimum the rule can in fact display **every** 36-periodic binary word.

Proof. Write the spatial size n=2^r h with h odd. The h-th roots label spatial primary components of thickness 2^r; every eigenvalue's Jordan thickness is at most that. In characteristic two the derivative of f_a at any root x≠1 is zero for a odd and nonzero for a even, because the two monomial exponents a+1,a−1 have the same parity. Thus an even a preserves thickness at all nonzero temporal eigenvalues; an odd a cannot preserve it when thickness is four. Any a class modulo h has an even representative at spatial size 4h, so we can search modulo h with no loss for the minimum, then restore parity.

For each odd h and each a mod h, compute three gcds with x^h+1: f_a+1, f_a²+f_a+1, f_a⁶+f_a³+1. Their nontriviality is precisely the presence of the primitive modes of orders 1,3,9. Each such temporal order uses a single irreducible factor over F2, so presence of one root makes all its Galois conjugates available. The finite gcd scan below finds h=21 as the least odd spatial factor allowing order nine; with an even shift and thickness four, that component itself supplies exact order 36. Necessity of 4|n follows from the Jordan bound and necessity of the order-nine mode from the odd part of 36. Thus 84 is sharp.

The same scan gives h=63 as the least h allowing all three primitive modes simultaneously, with a≡11,14,49,52 mod 63. For each valid XOR word w, encoded as its coefficient polynomial of length 36, gcd(w,x^36+1)=1. Consequently its minimal cyclic time recurrence is x^36+1 itself, not just a proper divisor of period 36. This follows from annihilation under cyclic shift, using reciprocity of x^36+1; a polynomial acting on the word annihilates it iff it vanishes in the cyclic algebra after multiplication by w (or its reflected version). Hence all three modes with thickness four are necessary. Conversely those modes with thickness four ensure all 36-periodic output words at one cell by the circulant recurrence criterion. The sharp minimum is 4×63=252. At n=252 every winning residue class just listed must use an even representative.

```js
const M=[2,4,3,12,18,36,9], F=(1n<<36n)-1n;
const R=M.map(m=>Array.from({length:m},(_,r)=>{let z=0n;for(let i=r;i<36;i+=m)z|=1n<<BigInt(i);return z;}));
const W=[];
function gen(i,or,xor,labels){if(i<R.length){for(let j=0;j<R[i].length;j++)gen(i+1,or|R[i][j],xor^R[i][j],[...labels,j]);return;}if(or===F)W.push([xor,labels]);}
gen(0,0n,0n,[]);
const step=x=>((x<<1n)&F)^(x>>35n)^(x>>1n)^((x&1n)<<35n);
const pop=x=>{let c=0;while(x){x&=x-1n;c++}return c;};
const stats=W.map(([x])=>x);
const D=[...new Set(stats.flatMap((x,i)=>stats.slice(i+1).map(y=>x^y)))];

const bit=i=>1n<<BigInt(i);
const deg=x=>x.toString(2).length-1;
const rem=(a,b)=>{while(a&&deg(a)>=deg(b))a^=b<<BigInt(deg(a)-deg(b));return a};
function gcd(a,b){while(b){const h=rem(a,b);a=b;b=h}return a}
const b=(h,a,k)=>{let r=0n;for(let j=0;j<=k;j++)if((j&k)===j){let x=(a*k+k-2*j)%h;r^=bit((x+h)%h)}return r};
let min1,min9,minAll,test=0;
for(let h=1;h<=315;h+=2){
 const D=bit(h)|1n, good=[], lone=[];
 for(let a=0;a<h;a++){
   const g1=gcd(D,b(h,a,1)^1n)!==1n;
   const g3=gcd(D,b(h,a,2)^b(h,a,1)^1n)!==1n;
   const g9=gcd(D,b(h,a,6)^b(h,a,3)^1n)!==1n;
   test++;
   if(g9){min9??=[h,a];lone.push(a)}
   if(g1&&g9){min1??=[h,a]}
   if(g1&&g3&&g9)good.push(a);
 }
 if(good.length){minAll=[h,good];break}
}
if(JSON.stringify([min9,minAll,test])!=='[[21,3],[63,[11,14,49,52]],1024]')throw Error('ring search');
const T=bit(36)|1n;
if(stats.length!==144||stats.some(w=>gcd(T,w)!==1n))throw Error('word lacks a mode');

```

This is an exact optimization over translated Rule 90 updates, not over arbitrary cellular rules, nonlinear observers, or arithmetic cover certificates.
