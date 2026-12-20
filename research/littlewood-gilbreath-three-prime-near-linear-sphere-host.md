# Near-linear admissible hosts for the three-prime Gilbreath board

The [all-depth polynomial host](https://github.com/eliottcassidy2000/math/blob/73dec3530061e54df224f8a3bf3da9e1c79046e3/research/littlewood-gilbreath-polynomial-span-divisibility-hosts.md) gave O_Q(K² log K) width for three selected primes. That case is special: the distinctness test is exactly avoidance of three weighted averages. A digit sphere followed by translation into primes cuts the width to

    O_Q(K exp(C sqrt(log K)))

for an absolute C and fixed Q. Every choice of three host shifts has all three half-gap difference-board entries positive, distinct and divisible by Q, and the host is admissible. Apply the [consecutive-prime subtuple theorem](https://arxiv.org/pdf/1311.7003#page=2) once K exceeds its fixed three-prime threshold. This supplies recurring bounded-span blocks of actual consecutive primes, not a leading-wall proof.

## The three failures and one sphere

Write x<y<z and a=(y−x)/2, b=(z−y)/2. The three entries a,b,|b−a| are positive and distinct exactly when b/a is not 1, 2, or 1/2. Equivalently no middle point is one of the weighted averages (x+z)/2, (2x+z)/3, (x+2z)/3. None of these relations is changed by a common affine translation or scaling.

Following [Behrend's digit spheres](https://pmc.ncbi.nlm.nih.gov/articles/PMC1078964/), use d digits from {0,…,D−1} in base B=3D. Select the most populated squared-norm shell. Its size is at least D^d/(1+d(D−1)²) and it lies in [0,N) for N=B^d. All three forbidden equations are carry-free in this base, so decode coordinatewise. For a strict convex combination of different vectors of the same norm, the squared norm is strictly smaller. Thus the middle vector cannot belong to the same shell. Taking d of order sqrt(log N) and D of size exp(O(sqrt(log N))) gives density ≥exp(−O(sqrt(log N))). Explicitly, for target K one may set d=ceil(sqrt(log K)), D=ceil(exp(log K/d+A)) with a sufficiently large absolute A; then N≤K exp(O(sqrt(log K))) and the shell size divided by log N exceeds any required fixed multiple of K for large K. The same method avoids any fixed finite list of rational gap ratios: choose B greater than the largest total weight times D−1.

## Translate, then impose admissibility

Let S be the shell. Candidate labels are 1+2Q(t+s), s∈S. For every prime p≡1 (mod 2Q) with (p−1)/(2Q)∈[2N,3N), and every s∈S, the translation t=(p−1)/(2Q)−s belongs to [N,3N). The fixed-modulus prime number theorem gives ≫_Q N/log N such primes. By averaging across fewer than 2N translations some t supplies ≫_Q |S|/log N primes, so one can retain K. They exceed K for large K. The retained primes themselves are admissible as shifts: residue zero is absent for any prime ≤K, and a prime >K cannot be covered by K residues. Every difference is a multiple of 2Q. Taking common slope 2Q in the subtuple theorem keeps the desired residue class and translation preserves the board.

This trick does not remove the quadratic lower bound for four or more selected primes in the earlier note: two disjoint equal gaps are a four-point relation rather than a strict convex combination of two same-norm endpoints.

## Small exact replay

The following run for Q=6, d=3, D=9 selects norm shell 65, finds 12 prime shifts of span 69,888, and verifies all 220 triples. This is a toy admissible host, not a claim that 12 reaches the theorem's threshold.

```js
function replay(Q,d,D){
const B=3*D,N=B**d, bins=new Map();
for(let j=0;j<D**d;j++){
let x=j,v=0,b=1,norm=0;
for(let i=0;i<d;i++){const a=x%D;x=Math.floor(x/D);norm+=a*a;v+=b*a;b*=B;}
if(!bins.has(norm)) bins.set(norm,[]);bins.get(norm).push(v);
}
const [shell,vals]=[...bins.entries()].sort((a,b)=>b[1].length-a[1].length)[0];
const P=new Uint8Array(8*Q*N).fill(1);P[0]=P[1]=0;
for(let p=2;p*p<P.length;p++)if(P[p])for(let j=p*p;j<P.length;j+=p)P[j]=0;
let host=[],t0=-1;
for(let t=N;t<3*N;t++){const h=vals.map(s=>1+2*Q*(t+s)).filter(p=>P[p]);if(h.length>host.length){host=h;t0=t;}}
let c=0;
for(let i=0;i<host.length;i++)for(let j=i+1;j<host.length;j++)for(let k=j+1;k<host.length;k++){
 const a=(host[j]-host[i])/2,b=(host[k]-host[j])/2,z=Math.abs(b-a);
 if(a%Q||b%Q||!z||a===z||b===z)throw Error("bad triple");c++;
}
return {shell,points:vals.length,t0,host,c,span:host.at(-1)-host[0]};
}
console.log(replay(6,3,9));
```
