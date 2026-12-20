# The zero-target bands start one penultimate half-gap earlier

Fix the actual odd-prime half-gap ancestry through 80,420,113. Append two synthetic positive half-gaps u,v; the full apex has depth 4,692,520. For **every u≥2,345,740**, exactly **1,375,049,050,961** positive final half-gaps give apex value **zero**, in **2,346,261** disjoint step-two bands. The stationary band is every positive **odd** half-gap through **1,172,685**. At the immediately preceding u=2,345,739 the zero fiber instead has **2,751,408,506,988** points in one complete odd interval. Hence the eventual threshold is sharp. The [one-target transition](https://github.com/eliottcassidy2000/math/blob/cce778bf566c7347eb0ed1370a89c072e6e5d94b/research/euler-gilbreath-even-apex-three-boundary-inputs.md) occurs one input later. At u=2,345,740, the zero fiber has split into bands but the one fiber is still a complete interval.

## Transfer of the paired backward-fold argument

Use [Weil's even-apex diagonal and reverse pairing](https://github.com/eliottcassidy2000/math/blob/1cd1759336f8bb965b63643b18b76c968a19ef9a/research/weil-gilbreath-two-gap-bands-at-the-even-apex.md), with old charges E_i, partial sums S_i=Σ_{j<i} E_j, total S=2,345,738, and first-input linear centers c_i=u−S_i. Start the reverse stationary radius at **0**, not 1. In each pair of reverse folds indexed i+1,i for even i, the active nonnegative part of [−R,R] at spacing two emits the moving band c_i+c_(i+1)±z, and changes its stationary radius to R+E_i. The central interval has no holes whenever E_i≤R+1. On the binary tail this is automatic for R≥0; by the time the short nonbinary collar is encountered the radius is already larger than 6 (the final stationary radius is 1,172,685, and at most 87 collar charges of size ≤6 can still be added).

The sharper threshold follows by adapting [Gauss's inherited-band estimate](https://github.com/eliottcassidy2000/math/blob/077b8899d73a0918ecd059b6037ba1fcd32bc745/research/gauss-gilbreath-even-apex-two-gap-small-threshold.md). If a band was born at odd index k, its radius R_k is the sum of the even charges from k+1 on, hence S_k+R_k≤S. At birth c_k−R_k≥2 for u≥S+2, making both reflection branches valid. For earlier i with l=k−i≥2, keeping its lower edge above the current center requires
```
u > (sum_{j=i+1}^k S_j + R_k − S_i)/(l−1).
```
The right side is at most S_k+(E_i+R_k)/(l−1). It is ≤S+1 when i≥174 (E_i≤1) or l≥7 (E_i≤6). For i<174 and l≤6, k≤179, so even the rough bound S_k+R_k+6≤1,074+1,172,685+6 is less than S. Thus emitted bands undergo only the prescribed pure translations, with no subsequent low reflections. Consecutive moving bands stay separated since S_k+R_k≤S; comparing their centers and radii gives separation at least 2(u−S)≥4 on the step-two lattice. The stationary band is separated from the first moving band as 2u−S_1−R_1−R_* is positive and greater than 2, using S_1≤6 and R_1,R_*≤1,172,685.

Compared with the seed-1 pairing, every moving radius is one smaller, losing exactly one mark in each of the 2,346,260 moving bands. The low radius falls from 1,172,686 to 1,172,685, switching from even to odd marks, with unchanged positive count 586,343. Therefore the zero count is 1,375,051,397,221−2,346,260=1,375,049,050,961. One tick below the threshold, the [exact two-parity envelope](https://github.com/eliottcassidy2000/math/blob/88f47a3cfb9e9809be760ca99427039eebc3853c/research/littlewood-gilbreath-full-apex-two-gap-exact-envelope.md#the-companion-zero-cutoff-and-all-late-depths) gives the entire odd interval through 5,502,817,013,975, using Euler's verified center sum at u=S+1. Beyond that interval the forward map is positive and linear. This proves sharpness. The endpoints are synthetic; no claim is made that they are prime or that the threshold is uniform in the frozen ancestry.

## Every higher apex height has the same finite multiplicity

Here is a further distinction from the many-point zero and one bands. Fix any integer h≥2 and **u≥2,345,740+h**. Exactly **4,692,521** positive final half-gaps have apex value **h**, independent of h and u in that regime. This threshold is sufficient; no sharpness is claimed for h≥2.

In the reverse calculation, do **not** seed only {h} when applying the central-interval recurrence. Seed the complete nonnegative parity set {h mod 2, h mod 2 + 2, …, h}. That computes the cumulative fiber for outputs at most h **of its parity**. It gives the same band centers as the seed-0 computation with every radius increased by h. The inequalities above still apply: at birth S_k+R_k≤S+h, and the sufficient condition becomes u≥S+h+2; the h terms cancel when comparing the stationary and first moving bands. Thus the cumulative count is
```
1375049050961 + 2346260*h + floor(h/2).
```
For h≥2 subtract the cumulative fiber with seed height h−2. It is on the same parity lattice and has the same band centers, with each radius smaller by two. This leaves two endpoints in every moving band and one positive endpoint in the stationary band, for 2·2,346,260+1=4,692,521. The law is an exact description of the locations, not just the count. For example at u≥2,345,742, the height-two fiber consists of the next odd site on each side of every moving zero band, and the one next stationary odd site. An elementary check of the same formula on all seven-charge binary tapes and seed heights 0 through 6 gives 896 toy cases; the full-size proof above instead uses the actual frozen prime diagonal plus the finite collar.

## Counting replay with the verified same diagonal

In the cited even-apex replay, keep the construction through the function get(i). Replace its count loop with:
```js
let R=0, moving=0;
for(let i=depth-2;i>=0;i-=2){
 const E=get(i);
 if(E>R+1)throw Error("central gap "+i);
 moving+=R+1;R+=E;
}
const stationary=Math.ceil(R/2), count=moving+stationary;
if(R!==1172685||stationary!==586343||count!==1375049050961)
 throw Error([R,stationary,count]);
```
