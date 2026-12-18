# A quarter splitting clock and verified affine endpoint runs through 10^12

Here is a sharper conditional upper bound for the fixed drift-30 affine tape, followed by a separate unconditional endpoint-primality search. The tape is the [minimum-initial-peak all-wheel choice](https://github.com/eliottcassidy2000/math/blob/40dede8d8ebe570be823566234213c7b89c8869d/research/gilbreath-affine-drift30-global-initial-height.md): positive heights u=18,v=523272, common drift h=30, and little-endian phase mask 23. The results concern its prescribed endpoints, not arbitrary Gilbreath runs or the existence of a consecutive occurrence.

## A splitting prime need not get a whole period to veto

Let f(n)=A+c+a n²+b n with fixed integers a>0,b,c. Suppose a divides b, so B=b/a is a fixed integer. Under Dirichlet GRH, any run of prime f(n) at n=0,1,…,N−1 satisfies

    N ≤ (1/2+o(1))(log A)²    as A→∞.

For a prime p>|B| with p∤2a where the discriminant is a nonzero square, the two root residues have sum −B modulo p. If B≤0, their smaller representative is always at most (p+|B|)/2. If B>0, either their sum is p−B, in which case the smaller is at most (p−B)/2, or their sum is 2p−B. In the latter case both roots lie strictly between p−B and p, so p divides one of the fixed list of integer evaluations f(−1),…,f(−(B−1)). Exclude those primes, not all primes with these start-dependent discriminants. For large A the evaluations are nonzero and positive.

Why this exclusion preserves the constant 1 in the least splitting-prime bound: let q be an imprimitive modulus of size Θ(A) for the discriminant's quadratic character χ, including the fixed factors to exclude primes up to |B| and dividing 2a. For x=(1+ε)(log A)², the h=2 case of equation (4.9) in [Lamzouri–Li–Soundararajan](https://arxiv.org/pdf/1309.3595#page=15) bounds the nonprincipal smoothed sum Σ_(n≤x) Λ(n)χ(n) log(x/n) in magnitude by √x log q+o(log² A). The principal smoothed sum is x+o(log² A) by the prime number theorem; omitting primes dividing q and their powers costs at most O(log q (log x)²). Higher prime powers in either sum contribute O(√x (log x)²), also little-o. Therefore the positive prime weight on χ(p)=+1 is at least (x−√x log q)/2+o(log² A). The extra excluded primes divide a product of O_a,b,c(1) integers of size Θ(A), so their weighted contribution is at most O_a,b,c(log A log x), still little-o. Some p≤x remains, and its earlier root has index at most (p+O(1))/2. At that index f(n)>p for large A, so it is composite. Let ε tend to zero. This argument uses the smoothed proof, not a call to a least-prime theorem with a larger artificial modulus containing all negative evaluations.

More generally if b/a has fixed reduced denominator d>1, no extra exclusion is needed to obtain the coefficient 1−1/(2d) instead of 1/2. The sum residue r satisfies dr+c₀=j p, with integral c₀ coprime to d and 1≤j≤d−1 for p large. The smaller root is at most (p+r)/2. This supplementary statement does not assert that constant is optimal.

## The half-turn tape gives a quarter, not a half

The [half-turn certificate](https://github.com/eliottcassidy2000/math/blob/67fca88bf3f1db714e3c29a878d2a39fc3a1d251/research/gilbreath-drift30-half-turn-splitting-clock.md) notes f₆(t)=f₂(t+1/2) and gives a (1/2+o(1)) log² A block bound. Interlace those two particular named endpoints. In half-block time n the polynomial is exactly

    F(n) = A + 1046544 + 30n² + 1046550n.

Its linear-to-quadratic ratio is the integer 34885. L complete blocks force F(n) prime for 0≤n<2L. The previous lemma therefore gives

    L ≤ (1/4+o(1))(log A)²                   [Dirichlet GRH].

Both savings are typed: the half-turn doubles the observations, while the root reflection shortens the obstructing half-block index. The constant is only an upper bound for this marked tape, not a matching lower bound or a leading-wall theorem.

## Unconditional endpoint replay to a trillion

The [previous finite sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/0dc39af1d0507876dd5a97f33ff3bba19c75d4f0/abstract-concepts/gilbreath-affine-prime-endpoints-two-kernel-large-sieve.md) found no start reaching ten additional prescribed prime endpoints up to 10^9. An exact CRT-filtered search through 10^12 finds **12** starts reaching ten, of which **three** reach eleven; none reaches twelve. The least start in the search reaching ten is 91719108197. Starts A≤1000 were also tested directly, with no survivor at ten.

| Start A | Additional prescribed prime endpoints | Actual next-prime gap |
|---:|---:|---:|
| 91719108197 | 10 | 14 |
| 130795361777 | 10 | 6 |
| 152918557067 | 10 | 6 |
| 184584360677 | 10 | 36 |
| 240532069627 | 10 | 64 |
| 255104964467 | 10 | 14 |
| 734980616107 | 10 | 12 |
| 802054979827 | 10 | 52 |
| 806920120177 | 11 | 6 |
| 810380964487 | 11 | 54 |
| 913868983667 | 10 | 26 |
| 955330982777 | 11 | 14 |

The prescribed first gap is 523272, so none of these endpoint witnesses is consecutive even at its first step. The published [Oliveira e Silva–Herzog–Pardi exhaustive prime-gap census](https://sweet.ua.pt/tos/bib/4.12.html) and [gap table](https://sweet.ua.pt/tos/gaps.html) also exclude this particular consecutive gap throughout their 4·10^18 verified range (maximum 1476). The new endpoint search uses a CRT prime bank through 29 to generate 505856 distinct residue classes modulo 6469693230. There are 78188569 candidates from these classes in (1000,10^12]. The remaining primes through 997 leave 42273; an exact base-two strong compositeness screen leaves 12, all subsequently proved prime at every required endpoint by trial division. A strong witness rejects only composites; no probabilistic primality judgment survives the final check.

Replay for the large range (JavaScript):

~~~js
const result=(()=>{

const X=10**12,k=10;
const off=[0];for(let i=0;i<40;i++)off.push(off.at(-1)+(((23>>(i%8))&1)?523272:18)+30*Math.floor(i/8));
const ps=[];for(let p=2;p<=997;p++){let yes=true;for(const q of ps){if(q*q>p)break;if(p%q===0){yes=false;break;}}if(yes)ps.push(p);}
const ok=ps.map(p=>{const a=new Uint8Array(p).fill(1);for(const z of off.slice(0,k+1))a[(p-z%p)%p]=0;return a;});
let W=1,rs=[0];
for(let i=0;i<10;i++){const p=ps[i],nx=[];for(const a of rs)for(let j=0;j<p;j++){const b=a+j*W;if(ok[i][b%p])nx.push(b);}rs=nx;W*=p;}
function screen(n){const x=BigInt(n);let d=x-1n,s=0;while(!(d&1n)){s++;d>>=1n;}let a=2n,y=1n;for(let t=d;t;t>>=1n,a=a*a%x)if(t&1n)y=y*a%x;if(y===1n||y===x-1n)return true;for(let i=1;i<s;i++){y=y*y%x;if(y===x-1n)return true;if(y===1n)return false;}return false;}
const primes=[];for(let p=2;p<=1000010;p++){if(p%2===0&&p!==2)continue;let yes=true;for(const q of primes){if(q*q>p)break;if(p%q===0){yes=false;break;}}if(yes)primes.push(p);}
function exact(n){if(n<2)return false;for(const p of primes){if(p*p>n)return true;if(n%p===0)return n===p;}throw Error("range");}
const rows=[];let before=0,past=0,MR=0,pseud=0;
for(let b=0;b<=X;b+=W)for(const r of rs){
 const A=b+r;if(A<=1000||A>X)continue;before++;
 let passes=true;for(let i=10;i<ps.length;i++)if(!ok[i][A%ps[i]]){passes=false;break;}
 if(!passes)continue;past++;
 for(let i=0;i<=k;i++)if(!screen(A+off[i])){passes=false;break;}
 if(!passes)continue;MR++;
 if(!off.slice(0,k+1).every(z=>exact(A+z))){pseud++;continue;}
 let i=k+1;while(i<off.length&&screen(A+off[i])&&exact(A+off[i]))i++;
 let q=A+2;while(!screen(q)||!exact(q))q+=2;
 rows.push([A,i-1,q-A]);
}
rows.sort((a,b)=>a[0]-b[0]);
return {X,k,W,states:rs.length,before,past,MR,pseud,rows,off:off.slice(0,16)};

})();
if(result.before!==78188569 || result.past!==42273 || result.MR!==12 ||
   result.pseud!==0 || result.rows[0][0]!==91719108197 ||
   result.rows.filter(row=>row[1]===11).length!==3 ||
   result.rows.some(row=>row[1]>11)) throw Error(JSON.stringify(result));
console.log(result);
~~~

Archive bridges used: [the next-prime reset seam](https://github.com/eliottcassidy2000/math/blob/f8dbc80cc09c6cc6f4dfdc51519318e279fec2f6/research/weil-gilbreath-next-prime-reset-seam-and-pulse-wheel.md) shows why the first composite phase, not simply the period, is the useful invariant; [the three-aspect half-turn cover](https://github.com/eliottcassidy2000/math/blob/cab3d1fca3f7a896c9f16404e2652637ca2a82dd/research/mondrian-three-aspect-mixed-odd-cycle-repair-and-capacitated-packing.md) separates sheet exchange from an invariant count; [the depth-six fixed-height CRT replay](https://github.com/eliottcassidy2000/math/blob/42e8c6f1597a2528898eb792d2fdfddb0704e773/research/littlewood-gilbreath-depth-six-wheel-profile-below-210.md) distinguishes endpoint admissibility from skipped composite checks. The analytical and finite results do not settle the actual consecutive-prime Gilbreath targets.

## The newly supplied quarter-turn tape reaches one eighth

The concurrent [quarter-turn certificate](https://github.com/eliottcassidy2000/math/blob/5b1803623fa36ccbd940d18cb66483a469e6bf9c/research/gilbreath-quarter-turn-affine-endpoint-clock.md) gives an all-wheel tape with mask 113, heights 3990 and 7980, and drift 7980. Its four odd phases are successive quarter shifts of phase one. In quarter-block time n=4t+j, 0≤j<4, those endpoints explicitly interlace to

    F_quarter(n) = A+7980+1995n²+5985n.

The linear-to-quadratic ratio is 3, so the root-reflection argument applies directly. Its two possible late backward slots n=−1,−2 share the single value A+3990. Excluding just the divisors of that value (besides fixed primes) preserves the splitting-prime constant. Since L complete blocks force the first 4L evaluations prime, the ceiling here is L ≤ (1/8+o(1))(log A)² under Dirichlet GRH. This is a conditional bound on a different fixed tape, not an improvement to the finite trillion-start census above or an assertion of the optimal clock constant.
