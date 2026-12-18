# The farther cap-42 order has the larger local prime weight

Use the [two least admissible spacings and their exact prime-89 guard covers](https://github.com/eliottcassidy2000/math/blob/b8f7350a6d403e90330df20e4d62145a49810900/research/littlewood-gilbreath-cap42-spacing150-exact-guard-ceiling-89.md). The two half-offset tapes are
     
    A=(0,1,21,27,34,40,60,72), B=(0,1,22,25,36,39,60,72).
     
Compare A then B at ordinary spacing 150 to B then A at 210, **without** reflecting either tape. Their marked 16-tuple singular series satisfy
     
    S(B,A;210)/S(A,B;150)
       = 12692074807104 / 1997651020625
       = 6.35349952322… .
     
This is also the ratio of the predicted consecutive-block leading coefficients under Hardy–Littlewood for the two marked tuples. The farther admissible alignment is locally heavier. Simultaneous reflection of an entire configuration does not change its own series; that is the separate reflection used in the [10-trillion finite scan](https://github.com/eliottcassidy2000/math/blob/b0918e33b10f18bc0ebde9056340327b13f8acfb/research/weil-gilbreath-cap42-spacing150-unrestricted-scan-1e13.md), which compares the first configuration with its reflection, not with the B-first configuration at 210.

## Exact finite comparison and the guard price

Let ν_p(H) be the number of occupied residues of the marked ordinary offsets. Each factor is (1−ν_p/p)/(1−1/p)^16. Both families have ν_p=16 above the largest span, 354, so the ratio is finite. The primes where the hole count differs are
     
    11,13,17,19,23,31,37,41,43,47,53,59,67,71,73,83,97,103,109,113,131,139.
     
A single prescribed admissible CRT guard residue at every prime through 89, as in the displayed covers, selects a tiny fraction of the local prime weight. Precisely, under the marked-tuple asymptotic in fixed progressions, the shares of the corresponding marked-hit main terms are respectively
     
    1/1063133693420926353408000000,
    1/6712868358276865553793024000.
     
Indeed, at each prime the admissible root classes are equidistributed in that conditional model; a single named class accounts for 1/(p−ν_p). Equivalently the progression's leading coefficient per unit range is the unrestricted coefficient divided by the product of the hole counts. The first cover therefore certifies conditional infinitude but need not provide a practical place to search early hits, even after digit restrictions are dropped.

To pass from marked tuples to two consecutive windows one does **not** need a second Hardy–Littlewood assumption about interlopers. There are a fixed 130 interior odd positions in these two windows. For each unwanted position, the standard [fixed linear-form upper sieve](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.538.pdf) bounds starts where it is prime together with the existing 16 positions by O(X/log^17 X) (locally obstructed patterns contribute only bounded exceptional equalities). A union bound is lower order than the assumed 16-tuple main term. No guard is needed in the between-window gap. This proves the conditional ratio for true consecutive blocks and separates it from the fraction lying in either explicit guard progression.

## Size check, not a finite prediction theorem

Euler products through 100,000 give series about 1.62·10^7 and 1.03·10^8. The tail multiplies each by a factor between exp(−256/100000) and 1, using 0≤−log(1−16/p)+16log(1−1/p)≤256/p² and summing over all integers above the cutoff. Inserting them in the *leading asymptotic expression* S ∫_[10^12,10^13] dt/log^16(t) gives about 0.000558 and 0.00355, respectively. These are not rigorous finite-range prime counts, probability estimates or error-controlled extrapolations of Hardy–Littlewood. They do show why a no-hit scan in that decade is not in conflict with the size of the leading expression. There is still no actual realization asserted here.

Replay for the exact quantities (prime list to 354 suffices):
     
    const A=[0,1,21,27,34,40,60,72], B=[0,1,22,25,36,39,60,72];
    const H=[A.concat(B.map(x=>x+75)),B.concat(A.map(x=>x+105))];
    const gcd=(a,b)=>b?gcd(b,a%b):a;
    const P=[];for(let i=2;i<=354;i++)if(P.every(p=>p*p>i||i%p))P.push(i);
    let n=1n,d=1n,G=[1n,1n];
    for(const p of P){
      const [f,r]=H.map(T=>p-new Set(T.map(x=>2*x%p)).size);
      n*=BigInt(r);d*=BigInt(f);const g=gcd(n,d);n/=g;d/=g;
      if(p<=89){G[0]*=BigInt(f);G[1]*=BigInt(r);}
    }
    console.log(String(n)+"/"+String(d),G.map(String));

The earlier [span-65 nearest-partner ratio](https://github.com/eliottcassidy2000/math/blob/dab118c2771f3960d0e56b82d4ebf19fb67efd7c/research/littlewood-gilbreath-span65-nearest-partner-and-singular-ratio.md) is a different pair of shapes. Here the two distances are chosen first by their local admissibility, yet the smaller distance and the larger tuple coefficient select opposite orders. Neither statistic supplies an actual prime occurrence or a proof of Gilbreath.

AI-assisted research.
