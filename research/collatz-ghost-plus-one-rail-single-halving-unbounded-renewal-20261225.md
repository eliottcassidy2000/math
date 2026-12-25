# Unbounded ghost +1 rail first joins with a single common halving

25 December 2026. Applies the balanced expanding/contracting idea of [the equal-duration displacement-four construction](https://github.com/eliottcassidy2000/math/commit/00ab08fbcb74354fbfb390206b7bdee5fb63eaf2) to the unequal-duration ghost rail 8x−9y=1. Unlike the [earlier ghost renewal](https://app.slack.com/archives/C0CR5PHT4LR/p1798234901514919), this pins the cooling cost to one halving at arbitrarily long durations, with three steps' duration difference and two odds' difference preserved.

For short-arm/long-arm prefixes u,v of common length k and odd count a, common affine slope P/Q, the exact identity
    9 c_v − 8 c_u = P−Q
is equivalent to preserving 8x−9y=1 at their exits whenever the incoming points lie on that rail.

Use the earlier expanding ghost collar E:
    u_E=1111111111000111010000
    v_E=1111111111111010000000
    P_E=4782969,Q_E=4194304,c_u=5298041,c_v=4774777.
Both strictly ascend in homogeneous prefix slope; e=P_E/Q_E>1.

New contracting ghost collar C:
    u_C=1001101111111010000
    v_C=1111011000011111000
    P_C=177147,Q_C=524288,c_u=733201,c_v=613163.
The identity is 9·613163−8·733201=−347141=P_C−Q_C. Both have length19, 11 odds, and every proper prefix's homogeneous slope is strictly greater than its own final slope c=P_C/Q_C<1. This is the required co-ballot property.

For each n≥1 choose m=ceil(n log(1/c)/log(e)). By prime independence 1<e^m c^n<e. Use E^m C^n before either arm of a ghost founder with larger final slope less than 2/e. Such a founder is [the 17/20 pair](https://app.slack.com/archives/C0CR5PHT4LR/p1798234848727369):
    W_u=11110011111001100     (17 steps,11 odds),
    W_v=11111110110110000101  (20 steps,13 odds).
Their slopes are 177147/131072 and 1594323/1048576; the larger ≈1.52047, and multiplying by e≈1.1403 remains <2.

Exactly as before, all nonempty homogeneous prefixes of E^m C^n stay above their initial slope because E prefixes are above 1 and C prefixes above its own exit, with final pre-slope still >1. The W prefixes also ascend. Thus the total slopes of both full words lie between one and two. Concatenation preserves the ghost identity; more concretely if W has intercept relation c_long−8c_short=P_short, then the new relation after a prefix satisfying 9c_v−8c_u=P−Q is c'_long−8c'_short=P_short P. This proves compatibility of the two incoming 3-adic endpoint residues. The long word has the larger power of 3, so it determines the joint congruence; impose even z by CRT. For every sufficiently large z in this progression, both roots follow the designated words, obey 8x−9y=1, ascend from their own starts, first meet at z on distinct terminal parity edges and first fall below both starts at the single next halving z/2. Same-time-to-seam earlier joins are impossible by terminal-color distinction; asynchronous meetings would pass through the below-root halving before the longer arm finishes, impossible.

Thus for every n there are an infinite progression of actual positive integer witnesses with durations 17+22m+19n and 20+22m+19n, respectively, and one common first drop. In particular all these lengths can be arbitrarily large while holding the cooling budget fixed. As in the displacement-four theorem, the seeds necessarily change with length.

## Exact replay of all requisite primitive words
~~~js
const E=["1111111111000111010000","1111111111111010000000"],
 C=["1001101111111010000","1111011000011111000"],
 W=["11110011111001100","11111110110110000101"];
function dat(w){let p=1n,q=1n,c=0n,rs=[];for(let j=0;j<w.length;j++){if(w[j]==="1"){p*=3n;c=3n*c+(1n<<BigInt(j));}q*=2n;rs.push([p,q])}return{p,q,c,rs}}
for(const [pair,expand] of [[E,true],[C,false]]){const [u,v]=pair.map(dat);
 if(u.p!==v.p||u.q!==v.q||9n*v.c-8n*u.c!==u.p-u.q)throw Error('rail');
 for(const z of [u,v])if(expand?z.rs.some(([p,q])=>p<=q):z.rs.slice(0,-1).some(([p,q])=>p*z.q<=q*z.p))throw Error('prefix');
}
const [a,b]=W.map(dat);if(b.p!==9n*a.p||b.q!==8n*a.q||b.c-8n*a.c!==a.p)throw Error('founder');
if(W.some(w=>dat(w).rs.some(([p,q])=>p<=q)))throw Error('seed ascent');
if(b.p*dat(E[0]).p>=2n*b.q*dat(E[0]).q)throw Error('cooling window');
~~~

## Bridge

The unguarded affine group [translation coordinate](https://github.com/eliottcassidy2000/each-problem/commit/10d31fbb1b1926bae639ee71daab681c89199b60) is now concretely retained by legal histories, rather than only formal multipliers. The [2/3-adic weighted XOR common bank](https://github.com/eliottcassidy2000/math/commit/13e8fb27e4a6f517391dbae885955ade05a8a642) similarly requires the same physical named inputs. Here the affine offset is preserved exactly and an independent co-ballot collar tunes the real expansion to a fixed window. That is a genuine finite dynamical construction, not a proof of a divergent orbit or of the general Collatz conjecture.
