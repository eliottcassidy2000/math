# Two-unit loss at the prime-3 wall: a mod-six gate for every even height

Start from [Gauss's row gcd identity](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md), [Fermat's height-five row-one residue bridge](https://github.com/eliottcassidy2000/math/blob/36bd981d6514f31aa8474d14da926d46b45bb17f/research/gilbreath_height_five_mod_three_bridge_linear_census_20261214.md), and the [white run endpoint test](https://github.com/eliottcassidy2000/math/blob/b8f0e94662422db52fbdcbabd6841bf31f95bb7d/research/hardy_gilbreath_height_five_white_run_endpoint_20261214.md). This extends the bridge method to a different budget, not a larger finite range for height five.

Normalize the prime gaps starting at 3. Suppose a top height G feeds wall height H≥2 with G−H=2. Let R_t be the full row in the final cone, and use the unique larger-parent route.

1. **Charges are 1,0, then a single 1.** The first toll is positive. The second full row R_2 begins with 1, so has gcd one. If every toll from R_2 onward were zero, the gcd identity would make its gcd equal H. A later charge is therefore mandatory. This spends both units with the first and a later toll, so the second toll is zero. The shallow n≤2 wall is binary directly.
2. **The initial motif is (G,G,1), up to reversal, and 3 divides G.** The first interval is (G,1); zero second toll means the next gap repeats its adjacent endpoint, so the possibilities are (G,G,1) or (G,1,1) and reversals. The only two contiguous twin gaps on the normalized prime tape are its opening pair (1,1), followed by a 2, not G. So the doubled G motif is forced. Two equal prime-gap steps 2G nonzero mod 3 would visit all three classes, impossible for three consecutive primes above 3. The opening gaps do not furnish an exception. Consequently G≡0 mod 3. For even H this is H≡4 mod 6.
3. **A whole row-one block is zero mod H+1.** Write r for the row of the last unit toll. The selected height up to that transition is G−1=H+1. Its entire row-one input is divisible by H+1: all tolls starting at row one and ending just before row r are zero; apply the gcd identity in that smaller cone. The row-one block has length r. When H is even, exactly r is the last odd wall depth: its cone slice contains an odd H+1, all slices from r+1 onward have gcd H by the zero tail, and the binary Pascal transform is invertible on the r-slice. Equivalently the r-slice is all odd, as its next slice is all even and it contains an odd entry.

For a *first* wall failure with even H, the flat-strip identity gives the exact position. If s=n−r, row r has strip (1,...,1,H+1) through index s. The forced row-one block is [s,n−1], and the immediately preceding row-one entry at s−1 must be ±1 mod H+1. The skipped value at step r is 1 and its entire row-one support other than that endpoint is divisible by H+1. That endpoint survives at the rim up to sign, just as in the centered toll.

## Exact finite screen, all even two-unit losses at once

In the first 1,048,576 half-gaps through prime 16,290,089, every interval in row one whose gcd is zero or at least five has length at most eight. (Zero is retained to make the test an overestimate.) But every even candidate wall depth ≥256 has last odd depth greater than eight. The first 256 actual depths were checked directly. Thus for every even H this budget cannot reach a hot wall in the prefix; in particular a height-6 origin cannot feed height 4 in that range. Height 6 could still feed 2 or 3 as far as this screen is concerned; this is not a full tier-six exclusion.

As an independent check the longest row-one block divisible by 5 is five. The replay maintains gcds of suffixes ending at the current row-one site; for equal gcd it retains the earliest start, since the longest representative always dominates and remains a representative after extension. A fixed endpoint has only logarithmically many distinct positive gcds (each strict drop divides the preceding gcd), plus possibly zero. Use the subset-XOR transform on the normalized gap parities for all wall bits; no deep integer rows are needed after the directly checked first 256.

```js
const L=17000000,N=1048576;
const z=new Uint8Array(L+1),P=[3];
for(let p=3;p*p<=L;p+=2)if(!z[p])for(let q=p*p;q<=L;q+=2*p)z[q]=1;
for(let p=5;p<=L&&P.length<=N;p+=2)if(!z[p])P.push(p);
if(P.length!==N+1)throw Error(P.length);
const X=P.slice(1).map((p,i)=>(p-P[i])/2), B=new Uint8Array(2**Math.ceil(Math.log2(N)));
X.forEach((x,i)=>B[i]=x&1);
for(let s=1;s<B.length;s*=2)for(let a=0;a<B.length;a+=s*2)for(let j=a;j<a+s;j++)B[j+s]^=B[j];
const direct=X.slice(0,256);for(let t=0;t<256;t++){if(direct[0]>1||(direct[0]&1)!==B[t])throw Error(t);for(let i=0;i<255-t;i++)direct[i]=Math.abs(direct[i+1]-direct[i]);}
const Y=X.slice(1).map((x,i)=>Math.abs(x-X[i]));
const gcd=(a,b)=>b?gcd(b,a%b):a;let gList=[], orMax=0, orAt=-1;
let smallAtLarge=0,r=0,run=0,even=0,globalMax=0;
for(let n=1;n<N;n++){
 run=(Y[n-1]%5===0)?run+1:0;globalMax=Math.max(globalMax,run);
 const v=Y[n-1], ng=[[v,n-1]];for(const [d,j] of gList){const e=gcd(d,v);if(ng.at(-1)[0]===e)ng.at(-1)[1]=j;else ng.push([e,j]);}gList=ng;
 for(const [d,j] of gList)if((d===0||d>=5)&&n-j>orMax){orMax=n-j;orAt=n-1;}
 if(B[n]){r=n;continue;}
 even++;
 if(n>=256&&r<=8)smallAtLarge++;
}

if(orMax!==8 || smallAtLarge!==0 || globalMax!==5)throw Error('two-unit screen');
console.log({N,lastPrime:P.at(-1),even,orMax,orAt,smallAtLarge,longestMod5Run:globalMax});
```
