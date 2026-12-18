# The abcd chorded staircase: exact Gauss–Hamilton decoding and the circular Collatz wedge

December 18, 2026. From the owner's quarter-circle image, add the requested outer chord d. This extends the [March staircase Young diagram and marked tournament tilings](https://github.com/eliottcassidy2000/math/commit/a68b3b5a78a80fc1338c0b4b030b82a4a967eecd), [Pollock moment-pair circle census](https://github.com/eliottcassidy2000/math/commit/51dd95e7b6fd78d25ac2a8b6690334fec5228d47) and [centered 1/8 Collatz wedge](https://github.com/eliottcassidy2000/math/commit/20fd6af34e29792af2fcdd0749eac3f52e35ee79). The new result relates a specific explicit family of tournament path counts to the **ordinary**, not primitive-only, Gauss circle count. It does not prove the [Chan–Pak Hamilton-path spectrum conjecture, §6.5](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) or Collatz.

## 1. The four marked sides and their lattice regions

Let the center be O=(0,0), radius R, quarter-circle endpoints (R,0),(0,R), and rectangle corner (x,y) on the arc. The pictured labels are a=R−x, c=R−y, b=√(x²+y²). The rectangle's two diagonals have equal length, so **b=R**. Completing the square gives

    R=a+c+sqrt(2ac)
    d=sqrt(2)R
    (b−a−c)^2=2ac,   d^2=2b^2.

The other root a+c−sqrt(2ac) is not greater than both a,c for positive a,c. Thus for integer a,c, the radius is integral iff 2ac is square; a nonzero integral radius cannot have an integral outer chord d. This is a true four-side constraint, not an assertion that every side can be an integer. The quadrangle bounded by the two radial segments a,c and the inner/outer chords b,d has oriented positive area

    (R²−xy)/2 = (R(a+c)−ac)/2.

At a fixed circle shell R², the product xy (equivalently this area) recovers the unordered pair x,y via (x±y)^2=R²±2xy. This is exactly the area/product sidecar needed by the old Pollock moment-card family and the modular multiplication-table overlap.

Let R be a positive integer. The straight chord d bounds the Young staircase L_R={(i,j)>=1:i+j<=R}, with area in cells R(R−1)/2. The circular arc bounds the Ferrers ideal D_R={(i,j)>=1:i²+j²<=R²}, with row lengths λ_i=floor(sqrt(R²−i²)). The extra boxes D_R\L_R are the **circular cap**. Write Q_R=|D_R| and W_R=#points of D_R with i<=j (one eighth of the full circle); D=floor(R/sqrt2) counts its diagonal. Then exactly

    Q_R=2W_R−D,
    N(R²)=1+4R+4Q_R=1+4R+8W_R−4D,

where N(X) is the full integer lattice-point circle count. The discrepancy is not the bare cap count: subtract πR² only after restoring the axis and diagonal marks. At R=25, Q=465, L=300, cap=165, D=17, W=241, N=1961. The chorded diagram therefore carries an exact integer circle count, distinct from the earlier primitive Farey norm ball.

## 2. One marked vertex makes an exact tournament decoder

For any Ferrers diagram λ inside an r by s rectangle, use two letters A and B, with r occurrences of A and s of B, in a chain word w. Put exactly s−λ_i B's before the i-th A; these counts are nondecreasing. A cell of λ is now a pair i<j in the word with w_i=A,w_j=B. Define its gap polynomial and first coefficient

    P_w(z)=sum_{i<j, A_i B_j} z^(j−i−1),     beta=P_w(0).

Then P_w(1)=|λ|. On the chain vertices orient every edge forward. Add one marked vertex v which beats every A and loses to every B. This is a tournament with one-vertex deletion transitive. The original archive's full staircase is the set of free arc cells; ours is a physically marked Ferrers subboard of a particularly simple tournament.

**Theorem.** Replace every chain vertex by t consecutive identical letters, keeping v single, and put q=2^t. Its directed Hamilton-path count is exactly

    H_t(w)=1+beta+(q−1)^2 P_w(q).

Proof at t=1: a path splits the chain into two increasing subsequences before and after v. If the first vertex after v is i and the last vertex before v is j with i<j, the required letters are A at i, B at j, and every vertex strictly between them can be assigned independently to either side. This gives 2^(j−i−1). If the two subsequences do not overlap in the chain order, the path puts v at a BA boundary, or at the start when the initial letter is A, or at the end when the final letter is B. Their combined count is 1+beta. Thus H_1=1+beta+P_w(2). In the t-fold word the number of adjacent AB pairs stays beta. Summing the weight over each t by t endpoint block gives exactly (2^t−1)^2 (2^t)^(j−i−1). This proves the formula for all t. In particular H_t is odd, since the constant coefficient beta is the parity of P_w(q). This is a direct path-count proof, not an assumption of a general formula for all tournaments.

### Recovering the whole radial staircase from a single Hamilton number

For a chain word of length n, take q=2^t>n+1. Every coefficient of P_w is at most n<q, and 1+beta<(q−1)^2. Division of H_t by (q−1)^2 gives quotient P_w(q) and remainder 1+beta. The base-q digits of its quotient therefore recover **all** gap counts without carry. Their sum is Q_R if λ=D_R. Do the same for the chord λ=L_R (or subtract its known triangular count). This is a constructive all-R Gauss-circle/Chan–Pak-family dictionary: one explicit Hamilton-path number and a known chain size determine the exact discrepancy. It does not say arbitrary odd numbers are outputs.

With only a finite residue read there is an even smaller exact relation: H_t modulo (q−1)^3 determines Q_R modulo q−1, because P_w(q)=P_w(1) mod(q−1); remove the named remainder 1+beta and divide by (q−1)^2. With t=3,5,7 the moduli q−1=7,31,127 are pairwise coprime. These give a common CRT read of Q_R mod 27559, recovering it outright whenever Q_R<27559. The Mersenne clocks here are *measurement precision for a single shape*, not Collatz trajectory lengths.

Exact sample table:

|R|t to decode|Q_R|straight staircase|extra cap|decimal digits of H_t|
|---:|---:|---:|---:|---:|---:|
|5|4|15|10|5|10|
|10|5|69|45|24|28|
|15|5|162|105|57|43|
|25|6|465|300|165|87|
|64|8|3149|2016|1133|304|
|144|9|16131|10296|5835|775|

The 57 at R=15 is the literal circular cap's cell count, not the degree of a Moore graph. The R=25 board has 465 cells rather than the separate degree-25 Euler clock's 25 states. The same radial rule explains how the growing triangle differs from the curved shape, rather than merely listing matches.

### A Chan–Pak obstruction to using only this one-vertex carrier

Removing initial B's and final A's leaves H unchanged. A nonempty essential word of length n starts A and ends B, so its endpoint pair alone contributes 2^(n−2); H<=X forces n<=2+floor(log2(X−1)). Thus a finite search at any X is complete even over arbitrarily large tournaments of this particular form. At X=501 the exact family attains 142 of the 251 odd numbers. It misses not just 7 and 21 but already 13; the complete finite gap test uses only n<=10 for this bound. This is a useful sharp limitation: the geometrically perfect one-hub model is insufficient for the general spectrum question. It suggests adding a second nontransitive marked vertex and testing which spectrum holes its same-shape interaction fills, not assuming that Gauss-circle enumeration proves surjectivity.

## 3. Actual 1/8 multiplication-table wedge on a circular hypotenuse

Use the archive's neighboring odd moduli m and m+2, with the same marked product xy in their common centered wedge 1<=x<=y<=(m−1)/2. Write xy=mq+r. A quotient decrease by one occurs iff r<2q; no two-wrap cell occurs in the centered wedge. The old proof via additive-character orthogonality gives equidistribution of (x/m,y/m,(xy mod m)/m) over the unit cube, along composite as well as prime odd m. Restrict it to a Jordan-measurable domain: the circular wedge

    0<u<=v,  u²+v²<=rho²,   0<rho<=1/2.

This is one eighth of a radius-rho disk at scaled side length one. For fixed (u,v) the limiting one-wrap probability is 2uv. Its integrated one-wrap mass per m² and conditional probability are respectively

    integral_D 2uv du dv = rho^4/8,
    Pr(one wrap | circular wedge) = rho²/pi.

Indeed in polar coordinates theta runs pi/4..pi/2 and radius 0..rho; angular integral of 2cos theta sin theta is 1/2, radial integral r³ is rho⁴/4, while area is pi rho²/8. At rho=1/2 (the circular portion of the centered half-side square), this is exactly **1/(4π)**, compared with **1/8** in the entire straight centered square wedge. At rho=1/2 the one-wrap cell count asymptotically is m²/128. This is genuinely geometric: the two wedge shapes have the same symmetry order but different product moments and thus different seam density.

Finite checks for R=(m−1)/2:

|m|circle wedge cells|one-wrap cells|fraction|
|---:|---:|---:|---:|
|101|973|76|0.078109|
|251|6116|488|0.079791|
|501|24503|1924|0.078521|
|1001|98095|7907|0.080606|
|2001|392547|31608|0.080520|
|4001|1570500|124748|0.079432|

The limit is 0.07957747... . These are table-cell proportions, not an empirical or assumed distribution of Collatz orbit marks. The marked-trajectory bridge must preserve the product and its changing quotient. This extends the old 1/8 wedge result to a curved Young boundary. No orbit descent follows from the density.

## 4. The exact lost mark: identical Hamilton series, different Collatz crossing

The [weighted marked tournament descent certificate](https://github.com/eliottcassidy2000/math/commit/505b5307bec7e6b6b700eac32d2a3bc53c6a3c1f) puts a different weight 2^(i+j)3^(r−i−1) on the same binary time-order rectangle. That ordered carry cannot be erased even by recording **every** H_t of our hub construction. Use A=odd and B=even:

    10110011, 11001011

Both have five odds and the identical polynomial P(z)=2+2z+z²+z³+z⁴, beta=2, so all replicated tournament path counts agree exactly. But their affine Collatz carries are 581 and 599, and their positive named legal seeds 25 and 243 give:

    25 ->38 ->19 ->29 ->44 ->22 ->11 ->17 ->26
    243->365->548->274->137->206->103->155->233.

The first crosses below its own start at step 2; the second at step 4. At the marked depth-eight endpoint the first is above its seed and the second below. This does NOT say the first orbit never descends (it does at step two). It proves that even the full H-series, far stronger than total area, does not determine the exact first crossing or endpoint inequality. The missing register is the ordered binary/ternary carry. This is why the circle census can be extracted from the tournament family, while using the same statistic alone for a Collatz proof fails.

## 5. Historical receipts and precise next fork

- [March S164 staircase tournament DNA](https://github.com/eliottcassidy2000/math/commit/a68b3b5a78a80fc1338c0b4b030b82a4a967eecd): odd hook lengths on the self-conjugate straight staircase; marked hypotenuse interface for growth. Our cap breaks straight symmetry but keeps its binary word and exact coefficient.
- [November Pollock moment-pair Gauss census](https://github.com/eliottcassidy2000/math/commit/51dd95e7b6fd78d25ac2a8b6690334fec5228d47): shell norm plus product uniquely identifies a factor pair. The requested quadrangle area provides that product coordinate exactly, while the new Hamilton decoder counts unmarked *cells* without merging equal products.
- [December centered table three-band seam](https://github.com/eliottcassidy2000/math/commit/20fd6af34e29792af2fcdd0749eac3f52e35ee79): straight wedge one-wrap density 1/8; applying the same proven equidistribution to the circle gives the product-moment density rho²/pi. That carries an actual proof mechanism rather than a coincident fraction.

The next Chan–Pak test is two-hub or three-hub composition with the same marked curvature bank: see which odd holes of the one-hub family (starting with 13) are filled and whether the added gluing carries exactly the missing ordered information. The next Collatz test is a paired read that adds the weighted 2/3 carry to the circular gap polynomial; a single height count cannot supply a deterministic exit. For the circle problem itself, a quantitative estimate on the marked decoded coefficient, uniform in R, is still needed. An estimate of gigantic H_t or its leading digit alone is not such an estimate.

## Replay

```js
function word(R,straight=false){let w=[],B=0;for(let i=1;i<=R;i++){let len=straight?R-i:Math.floor(Math.sqrt(R*R-i*i)),before=R-len;while(B<before){w.push(0);B++}w.push(1)}while(B<R){w.push(0);B++}return w}
function hub(w,t=1){let H=1n,S=0n,prev=0;for(let v of w)for(let j=0;j<t;j++){if(!v)H+=S+BigInt(prev);S=2n*S+BigInt(v);prev=v;}return H}
function prof(w){let P=Array(w.length).fill(0),beta=0;for(let j=0;j<w.length;j++)if(!w[j])for(let i=0;i<j;i++)if(w[i]){P[j-i-1]++;if(j===i+1)beta++;}return [P,beta]}
function val(P,Q){let z=0n;for(let i=P.length-1;i>=0;i--)z=z*Q+BigInt(P[i]);return z}
function decode(H,t){let q=1n<<BigInt(t),d=(q-1n)**2n,b=H%d-1n,z=H/d,P=[];while(z){P.push(Number(z%q));z/=q}return [P,Number(b)]}
function Q(R){let s=0;for(let i=1;i<=R;i++)s+=Math.floor(Math.sqrt(R*R-i*i));return s}
function seam(m){let R=(m-1)/2,n=0,c=0;for(let x=1;2*x*x<=R*R;x++)for(let y=x;x*x+y*y<=R*R;y++){n++;let z=x*y;if(Math.floor(z/m)-Math.floor(z/(m+2))===1)c++;}return [m,n,c,c/n]}

let checked=0;
for(let k=1;k<=10;k++)for(let m=0;m<1<<k;m++){
 let w=Array.from({length:k},(_,i)=>(m>>i)&1),[P,b]=prof(w);
 for(let t=1;t<=3;t++){let q=1n<<BigInt(t);
 if(hub(w,t)!==1n+BigInt(b)+(q-1n)**2n*val(P,q))throw Error("profile");checked++}
}
if(checked!==6138)throw Error("checks");
for(let R of [5,10,15,25,64,144]) {
 let w=word(R),t=Math.ceil(Math.log2(2*R+2)),H=hub(w,t),[P,b]=decode(H,t);
 if(P.reduce((a,b)=>a+b,0)!==Q(R))throw Error("decode");
}
const hset=new Set([1n]);for(let k=2;k<=10;k++)for(let m=0;m<1<<k;m++){
 let w=Array.from({length:k},(_,i)=>(m>>i)&1);
 let H=hub(w);if(H<=501n)hset.add(H);
}
if(hset.size!==142||hset.has(13n)||hset.has(7n)||hset.has(21n))throw Error("spectrum");
const w0=[..."10110011"].map(Number),w1=[..."11001011"].map(Number);
if(JSON.stringify(prof(w0))!==JSON.stringify(prof(w1)))throw Error("gap polynomials");
console.log([101,251,501,1001,2001,4001].map(seam));
```

Independently counted actual Hamilton paths by subset DP for all 254 binary words of lengths1..7; every count matched the one-hub formula.
