# Exact endpoint-chart fibre intervals, and prime-labelled next-bit aliases at every precision

Use the atlas's [staircase address versus survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md), [Hadamard's fixed-prefix endpoint countermodel](https://github.com/eliottcassidy2000/math/blob/30fb5c39bf988bdeb95730646f01a71952b089c9/research/gilbreath_exact_prefix_unbounded_prime_endpoint_same_lower_chart_20261214.md), and [Cauchy's exact last-gap test](https://github.com/eliottcassidy2000/math/blob/518a44bb88b7a03a7ec17d9a893bf8c99afe3134/research/gilbreath_actual_wall_last_prime_mod4_chart_countermodel_20261214.md). The arithmetic distinction throughout is a prime endpoint versus the immediately next prime. Our two constructions do not contradict the latter condition or the [bounded higher-precision census on the exact prefix](https://github.com/eliottcassidy2000/math/blob/d449722946c26fa1151dd64f767182ba875995be/research/gilbreath_single_terminal_gap_all_higher_precision_census_20261214.md).

## A full chart has an exact interval of attainable heights

Fix all but the terminal gap of a prefix. Only the last cell in each row moves; its heights obey z_(t+1)=|z_t−A_t|, where the fixed drivers A_t are the right edge of the old prefix. Fix H≥2 (not necessarily a power of two), a prescribed residue chart r_t in [0,H−1] on this moving edge, and permit the initial gap to range over any interval in one class r_0+H Z. The set of compatible **heights at each row** is either empty or a whole interval in r_t+H Z. The two extrema, plus feasibility, are computed by one pass. This refines the raw-radius recurrence before a single final residue test: here all intermediate residues must agree.

**Proof / algorithm.** At a row, keep the lowest and highest compatible inputs in class r. For output class q, the forward side is permitted iff r−A≡q, and the reflected side iff A−r≡q. If just one side is permitted, clip the current interval to that side of the kink A then map its endpoints monotonically. If both are allowed, all inputs are permitted; adjacent inputs on the H-grid differ by H, so the fold cannot jump over a point of the output H-grid. The minimum is at the admissible grid point nearest A, the maximum at an endpoint. If neither side is permitted the fibre is empty. Induct. Inclusivity at a tie causes no ambiguity. In particular with unbounded input, only a forced negative side can first cap the height. A target apex attained this way has an explicit parent at each step, one of A±z in the stored interval, giving a witness in linear time. Restricting the input cap makes feasibility monotone, so the least input for a target is obtainable by binary search as well.

**Sharp cap at the first forced negative comparison.** Let t be the first negative comparison of the real reference for which the positive sign would give a different chart residue; set C_t=Σ_(j≤t)A_j and q=r_(t+1). Every compatible new input x obeys x≤C_t−q, since all earlier folds give z_t≥x−Σ_(j<t)A_j and this one requires z_t≤A_t−q. This bound is attained for the chart truncated just after this comparison, with x=C_t−q: earlier folds all take the forward branch since A_t≥q, and earlier negative reference folds were transparent modulo H. The input belongs to the original H-class by backwards modular substitution. Later rows can reduce feasibility. Requiring x in the strictly thinner 2H-class is a separate condition: this interval theorem is for one class at the same precision as the chart; endpoint parity/primality can remove heights.

## A depth-two prime-labelled alias for every fixed H=2^h≥4

There are pairs of prime packets (2,3,Q,P) and (2,3,Q,R) with P<R, exact common first gap 1 and common prime prefix (2,3,Q), whole situated mod-H chart equal, all prime labels matching modulo 2H, but apices differing by H modulo 2H. The prefix need not itself be consecutive through Q. Such an alias at depth one is impossible: with (2,3,P) and P>3, its apex P−4 is affine (the same formula gives 1 at P=5), and fixed input mod 2H fixes it mod 2H.

For depth two put a=Q−3, so the drivers are (a,a−1). Choose the two new gaps x=P−Q and y=R−Q in the same class a−H/2 mod 2H, with a/3<x<2a/3 and 4a/3<y<5a/3, and a sufficiently large. The first folds are on opposite branches, with outputs a−x and y−a, both H/2 modulo H. The last folds are both negative (both intermediate heights are below a−1). Therefore the two apices x−1 and 2a−1−y differ by 2a−x−y≡H (mod 2H). As Q tends to infinity through primes, the endpoint intervals are fixed-proportion intervals at scale Q, and their common residue for P,R is odd. The classical fixed-modulus prime number theorem in arithmetic progressions supplies both primes in their respective intervals, uniformly across the finitely many odd classes for fixed 2H. No simultaneous prime-tuple assumption is invoked. Example H=8: (2,3,19,31) versus (2,3,19,47), apices 11 and 3.

## A separate all-precision integer alias with the entire earlier wall at 1

For H=2^h, h≥3, take the exact earlier gap list (1,2,4,…,H/2,3H/4), then append either x=H/4 or x'=H/4+2H. Every earlier wall height is 1. Indeed the geometric starting rows reproduce the geometric prefix under taking differences; the last old diagonal first gives H/4, then zero, then follows the decreasing dyadic steps to 1. Its driver vector for the new endpoint begins with 3H/4, then H/4,0,H/8,H/16,…,1. All drivers after the first sum to H/2−1. The x launch first reflects to H/2; x' first advances to 3H/2. All later folds go forward, hence the two final heights are 1 and H+1, and the entire mod-H chart is the same while the input class modulo 2H is fixed. This integer construction neither requires labels to be prime nor says that the earlier wall-one pattern can coexist with the all-prime construction at every scale.

## Check on actual prefixes

Independently checked depths 2–8192 with the true consecutive prefix before the terminal gap. At H=8, in bounded cases, there are 3,145 larger integer gaps with matching full mod-8 chart and matching input mod 16; 455 have a prime terminal label. None changed the apex or its next bit. The single unbounded depth in this range is 3 (depth 1 was excluded); its far ray has the same next bit. This agrees on bit exclusion with Riemann's larger scan. The quantity 455 counts replacement labels, not depths, and does not impose immediate successor. The all-precision synthetic witnesses therefore concern a structural distinction, not an actual-prefix defeat.

## Small replay

```js

function mod(x,H){return (x%H+H)%H;}
// Each range is [least height, greatest height] in one residue class.
function step([lo,hi],r,q,A,H){
 const pos=mod(r-A,H)===q, neg=mod(A-r,H)===q;
 if(!pos&&!neg)return null;
 if(pos&&!neg){lo=Math.max(lo,A+q);return lo>hi?null:[lo-A,hi-A];}
 if(neg&&!pos){hi=Math.min(hi,A-q);return lo>hi?null:[A-hi,A-lo];}
 const x=A+mod(r-A,H);
 const clamp=u=>Math.min(hi,Math.max(lo,u));
 return [Math.min(Math.abs(clamp(x)-A),Math.abs(clamp(x-H)-A)),
         Math.max(Math.abs(lo-A),Math.abs(hi-A))];
}
function fold(A,x){const out=[];for(const a of A){x=Math.abs(x-a);out.push(x);}return out;}
function drivers(a){const out=[];for(;a.length;a=a.slice(1).map((x,i)=>Math.abs(x-a[i])))out.push(a.at(-1));return out;}
function check(A,x,y,H){const u=fold(A,x),v=fold(A,y);if(mod(y-x,2*H)||u.some((w,i)=>mod(w-v[i],H))||mod(u.at(-1)-v.at(-1),2*H)!==H)throw Error([A,x,y,H]);return [u.at(-1),v.at(-1)];}
for(let k=3;k<=25;k++){
 const H=2**k,p=Array.from({length:k},(_,i)=>2**i);p.push(3*H/4);
 const D=drivers(p);const [a,b]=check(D,H/4,H/4+2*H,H);
 if(a!==1||b!==H+1||p.some((_,i)=>drivers(p.slice(0,i+1)).at(-1)!==1))throw Error(k);
}
function prime(z){if(z<2)return false;for(let j=2;j*j<=z;j++)if(z%j===0)return false;return true;}
for(const [H,Q,P,R,a,b] of [[4,17,29,37,11,7],[8,19,31,47,11,3],[16,29,47,79,17,1],[32,59,67,131,7,39],[64,107,179,307,71,7],[128,199,331,587,131,3],[256,433,479,991,45,301],[512,797,823,1847,25,537]]){
 if(![Q,P,R].every(prime)||check([Q-3,Q-4],P-Q,R-Q,H).join()!=[a,b].join())throw Error(H);
}
let rng=91653,N=0;
function draw(n){rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return (rng>>>0)%n;}
for(let i=0;i<25000;i++){
 const H=2**(1+draw(6)),A=Array.from({length:1+draw(13)},()=>draw(121)),x=1+draw(130);
 const r=mod(x,H),ref=fold(A,x).map(v=>mod(v,H));
 let lo=r+H*draw(3),hi=lo+H*draw(21),vals=[];
 for(let y=lo;y<=hi;y+=H){const d=fold(A,y);if(d.every((v,j)=>mod(v,H)===ref[j]))vals.push(d.at(-1));}
 let v=[lo,hi],rr=r;for(let j=0;j<A.length&&v;j++){v=step(v,rr,ref[j],A[j],H);rr=ref[j];}
 vals=[...new Set(vals)].sort((a,b)=>a-b);
 if(vals.length===0 ? v!==null : v===null||v[0]!==vals[0]||v[1]!==vals.at(-1)||v[1]-v[0]!==H*(vals.length-1))throw Error([A,H,ref,lo,hi,vals,v]);
 N++;
}
console.log("exact interval checks",N);

```
