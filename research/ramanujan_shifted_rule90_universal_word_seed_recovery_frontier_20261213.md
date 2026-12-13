# Shifted Rule 90: the Pareto boundary between universal words and reversible state reads

The [shift-optimized calculation](https://github.com/eliottcassidy2000/math/commit/ad84a7b3566ace585519b573dab6cfd741eb6af5) finds the smallest rings for one autonomous period-36 state (84 sites) and for all period-36 words at a named cell (252). Add a third demand: from fixed raw cell traces recover **every** periodic state, not just choose one designated seed for each word. Use the [spatial-recovery staircase](ramanujan_rule90_state_recovery_two_cells_and_decimation_staircase_20261213.md), the [one-cell readout atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/one-cell-circulant-recurrence-and-rule90-readout.md), and the older [periodic Pascal archive](../05-knowledge/results/gilbreath_pascal_mersenne_phase_clock_20261212.md). This is a concrete cellular obstruction, distinct from the [arithmetic cover shadow](ramanujan_78557_rule90_shadows_exact_arithmetic_fibers_20261213.md).

## Main result

Fix P=9·2^s, s≥0. Allow any fixed shift a, and require that (i) one named cell can display every binary word of period dividing P from some P-periodic seed, and (ii) K fixed named cells, read over time, recover the entire P-periodic seed space. Then the smallest ring size is:

| Recovery-cell budget K | Minimum ring size |
| ---: | ---: |
| 1 | impossible |
| 2,3,4,5 | 105·2^s |
| ≥6 | 63·2^s |

For P=36 the sharp alternatives have **252 cells and six recovery taps**, or **420 cells and two recovery taps**. At 252 the shortest sample staircase has one time column of height 36 and five of height 4 (56 bits). At 420, shift 18 has columns of height 36 and 12 (48 bits), and the two cells can be separated by any distance coprime to 15. Thus the larger ring has smaller promised-state dimension and cheaper full recovery. The minimal autonomous 84-site shift-4 example is one-tap recoverable (32 bits), but it cannot display arbitrary period-36 words: the order-one mode is missing.

## Edge multiplicity, not just spectral presence

For N=2^r h with h odd, write f_a(z)=z^(a−1)(1+z)^2 on h-th roots. For each temporal order j∈{1,3,9}, the primitive roots are one Frobenius orbit over F2. Let d_j be the number of spatial roots mapping to *each* of its temporal roots. The three values are exact gcd degrees with X^h+1 divided by 1,2,6, respectively, using the temporal polynomials Y+1, Y²+Y+1, Y⁶+Y³+1 evaluated at Y=f_a modulo X^h+1. Each d_j must be positive for universality.

If a is even, the spatial derivative is nonzero at every selected root z≠1. Thus universality needs r≥s and the promised states have local thickness 2^s. The spatial recovery theorem gives precisely max(d_1,d_3,d_9) cells. If a is odd, f_a is the square of z^((a−1)/2)(z+1), whose derivative is nonzero at nonzero z. If s≥1, universality then needs r≥s+1; each temporal block has two spatial generators per root, so the tap budget doubles rather than improving. At s=0 allowing odd a cannot help the root counts, since every residue mod odd h already admits an even representative. Consequently the minimum possible size follows from a search over h and all shift residues, with the factor 2^s separated exactly.

**Why one tap is impossible at any size.** Universality includes the nonzero constant time word. At least one spatial root z maps to λ=1, and z≠1 since f_a(1)=0. Its Frobenius orbit has size at least two. Those two dimensions for the identical temporal eigenvalue cannot be separated by one raw cell over time. This rules out one-tap full recovery, not programming one arbitrary word with a chosen canonical seed.

**Exact finite boundary.** The 2,809-case gcd replay over all h≤105 and a mod h finds no universal carrier below h=63, agreeing with Hadamard. At h=63 the four universal residues 11,14,49,52 all give (d_1,d_3,d_9)=(6,1,1). No universal residue below h=105 uses fewer than six taps. At h=105 residues 3,18,45,60,87,102 give (2,2,1), with even representatives available. The staircase counts follow: at h=63 the ubiquitous first cell sees all nine base time modes, and the remaining five only see the constant mode; at h=105 the second cell must still see the order-three component. Each contributes its thickness 2^s. No claim about arbitrary nonlinear observers follows from this count.

At h=105, shift 18, the two distinct spatial roots above temporal 1 have ratio of order 3, while those above each primitive temporal cube root have ratio of order 5. The two-cell determinant therefore vanishes exactly at separations divisible by 3 or 5, which proves the spacing criterion (the nonzero determinant lifts through every dyadic thickness). The replay checks the ratios in F_(2^12) and checks direct binary matrix ranks at 84,252,420. It does not rely on finding any physically large trace or choosing any arithmetic cover multiplier.

```js
const bit=i=>1n<<BigInt(i),deg=x=>x?x.toString(2).length-1:-1;
function gcd(a,b){while(b){let t=a;while(t&&deg(t)>=deg(b))t^=b<<BigInt(deg(t)-deg(b));a=b;b=t;}return a;}
let B={},tests=0,D={};
for(let h=1;h<=105;h+=2)for(let a=0;a<h;a++){
 let p=bit(h)|1n;
 const F=k=>{let z=0n;for(let j=0;j<=k;j++)if((j&k)===j)z^=bit(((a*k+k-2*j)%h+h)%h);return z;};
 const d=[deg(gcd(p,F(1)^1n)),deg(gcd(p,F(2)^F(1)^1n))/2,deg(gcd(p,F(6)^F(3)^1n))/6];tests++;
 if(h===21&&a===4)D["84"]=d;
 if(h===63&&a===14)D["252"]=d;
 if(h===105&&a===18)D["420"]=d;
 if(d.every(v=>v))for(let K=Math.max(...d);K<=6;K++)B[K]??=h;
}
if(JSON.stringify(B)!=='{"2":105,"3":105,"4":105,"5":105,"6":63}'||JSON.stringify(D)!=='{"84":[0,1,1],"252":[6,1,1],"420":[2,2,1]}')throw Error("spectrum scan");
const q=4096,poly=0x1053;
function mul(x,y){let r=0;while(y){if(y&1)r^=x;y>>=1;x<<=1;if(x&q)x^=poly;}return r;}
function pow(x,n){let r=1;while(n){if(n%2)r=mul(r,x);x=mul(x,x);n=n/2|0;}return r;}
if(pow(2,4095)!==1||[3,5,7,13].some(p=>pow(2,4095/p)===1))throw Error("field");
let S=new Map(),z0=pow(2,39);
for(let j=0;j<105;j++){let z=pow(z0,j),lambda=mul(pow(z,17),mul(z^1,z^1));if(lambda&&pow(lambda,9)===1)S.set(lambda,[...(S.get(lambda)||[]),z]);}
for(let h=0;h<105;h++){
 let ok=[...S.values()].every(z=>z.length===1||pow(z[0],h)!==pow(z[1],h));
 if(ok!==(h%3!==0&&h%5!==0))throw Error("spacing");
}
const span=rows=>{let S=new Map();for(let x of rows)while(x){let d=deg(x);if(S.has(d))x^=S.get(d);else{S.set(d,x);break;}}return S.size;};
for(const [N,c,lengths] of [[84,4,[32]],[252,14,[36,4,4,4,4,4]],[420,18,[36,12]]]){
 let A=bit(N)-1n,sh=(x,j)=>{j%=N;return (((x<<BigInt(j))&A)|(x>>BigInt(N-j)));};
 let pow=[1n];for(let i=1;i<=36;i++)pow.push(sh(pow[i-1],c+1)^sh(pow[i-1],c-1));
 let base=Array.from({length:N},(_,i)=>sh(pow[36]^1n,i));
 let O=lengths.flatMap((l,i)=>Array.from({length:l},(_,j)=>sh(pow[j],i)));
 if(span(base)+O.length!==N||span([...base,...O])!==N)throw Error("direct read rank");
}
console.log({tests,B,D});
```
