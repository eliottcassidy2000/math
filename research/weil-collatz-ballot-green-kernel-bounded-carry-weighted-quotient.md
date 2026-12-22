# Bounded Collatz carry at critical mean: a sharp ballot-Green scale and a polynomial quotient floor

2026-12-22. Strengthens [Riemann's no-exponential-saving lower bound](https://github.com/eliottcassidy2000/math/blob/768a5e6298888934b035240c267c8eea0cc3bf12/research/riemann-collatz-critical-endpoint-quotient-no-exponential-saving.md) and addresses [Shannon's weighted compression question](https://github.com/eliottcassidy2000/math/blob/d0c0f08caa3ea4b44e5e0e63b2ee8794daed6302/research/shannon-collatz-cyclic-minplus-endpoint-codebook-mean-capacity.md). In Hardy's independently realizable signed unit-start endpoint bank at height H=2*3^L and critical mean beta L, beta=log2(3), the capacity is at least c/L times the raw codebook, improving the previous c/L^2. At Shannon's critical tilt t=(beta-1)/beta and W=t/(1-t), the normalized weight sum of the unmarked quotient, and even the positive height-slotted unit-start quotient on either sign, is at least c/sqrt(L). All constants positive and absolute. This excludes faster-than-square-root decay in the weighted quotient, but does not show it decays at all. No common forward orbit is constructed.

## 1. An elementary killed-walk kernel

Use independent geometric letters A_i>=1 with law P(A_i=a)=t^a/W, of mean beta. Let X_j=beta*j-P_j, P_j=sum_(i<=j) A_i. The step beta-A_i and its negative are centered, finite variance, with one bounded and one geometric tail. For either step law the survival from x>=0 through n is <=C(1+x)/sqrt(n+1). Here is a proof specific to these steps, to avoid uniform moving-slope assumptions. For x<h, stop at the first exit from [0,h); the conditional first and second moments of the excess beyond either boundary are uniformly bounded (bounded steps or geometric memorylessness). Exit time has finite moments since a sufficiently long same-direction run exits any fixed interval. Optional stopping on the linear martingale gives P(upper exit)<=(x+C)/h. The square martingale gives E(exit time)<=C h(1+x) for h>=1, since the exit square is bounded in expectation by O(1)+O((h+1)^2) times the upper-exit probability. Survival through n is at most the upper-exit probability plus the probability exit time >n. Set h=sqrt(n) and use Markov's inequality; x>=h and n<=1 are trivial. This is an elementary version of standard finite-variance ballot estimates (see also [Addario-Berry and Reed](https://arxiv.org/abs/0802.2491), not needed as an external premise here).

The unconditioned exact endpoint point-mass bound is O(1/sqrt(n+1)) uniformly: the sum of n letters is negative binomial; equivalently integrate its geometric characteristic function, with modulus <=exp(-c theta^2) on [-pi,pi]. Split into three near-equal blocks. The first must survive from x, the reversed last from y, and the middle must hit one exact displacement. Independence and summing the two exterior segments yield, for real x,y>=0 in the appropriate translated unit lattice,

    K_n(x,y) = P_x(X_n=y, all intervening positions >=0)
             <= C (1+x)(1+y)/(n+1)^(3/2).

The case n=0 is included after increasing C. No independence of actual Collatz valuations is being asserted; this probability is a counting device for deliberately chosen independent letters.

## 2. The good rotation count improves with the endpoint deficit

Fix m and a total S with delta=beta*m-S>=0, delta<=D sqrt(m) for any fixed D. Let G be the event X_j>=0 for all j<=m, X_m=delta. Every cyclic word has at least one good rotation by cutting at a maximum of P_j-jS/m. In fact at least delta/(beta-1) good **cut positions**, counted with multiplicity, follow from a one-sided cyclic record argument. Extend the X path periodically with drift delta. For delta>0 let F(k)=min_(i>=k) X_i. It is finite, nondecreasing, and F(k+m)=F(k)+delta. Whenever F(k+1)>F(k), X_k=F(k) and the rotation at k stays nonnegative; that increment is at most X_(k+1)-X_k<=beta-1. The increments sum to delta. Averaging over all ordered compositions with that total (rotation preserves the uniform law, even for periodic words) proves

    P(G | P_m=S) >= max(1,delta/(beta-1))/m.

By Stirling in the exact negative-binomial mass, P(P_m=S)>=c_D/sqrt(m) uniformly on this band. Hence P(G)>=c_D (1+delta)/m^(3/2).

## 3. Uniform bounded exponential carry, not merely the maximum walk height

The integer affine carry for an m-letter suffix is C_m=3^(m-1) sum_(j=0)^(m-1) 2^(-X_j). The killed-walk kernel and Markov splitting give

    E[2^(-X_j) ; G] =
        sum_{x>=0 in shifted lattice} 2^(-x) K_j(0,x) K_(m-j)(x,delta)
     <= C(1+delta)/[(j+1)(m-j+1)]^(3/2).

Here the sum of (1+x)^2 2^(-x) is uniformly bounded over every unit lattice shift. Divide by P(G), sum over j, and split the summation at m/2. The factor m^(3/2) cancels the larger denominator, leaving the convergent sum of (j+1)^(-3/2). Consequently

    E[C_m/3^(m-1) | G] <= B_D/2

for an absolute B_D depending only on the fixed normalized endpoint band D. At least half of the good compositions therefore have C_m<=B_D*3^(m-1). This bound has no factor m, unlike the worst-case ballot carry bound. In a fixed-total shell the count with such bounded carry is at least c_D (1+delta)/m * binom(S-1,m-1).

There is also a sharp order upper bound for this bounded-carry strategy. For each fixed B>=1, C_m<=B*3^(m-1) forces X_j>=-log2 B for all j<m; if delta>=0 this holds at j=m too. Applying K_m(log2 B,delta+log2 B) and dividing by the local point mass bounds the fraction by C_(B,D)(1+delta)/m. Thus constant carry range retains precisely the ballot order whenever B is sufficiently large. This does not assert that all useful carries must be bounded.

## 4. Endpoint residues, critical mean, and Shannon's weighted mass

On a fixed total S, the integer C_m is injective: subtract the leading 3^(m-1), read the first exponent from v2, divide and repeat; S supplies the final exponent. Distinct carries in an interval of length B_D*3^(m-1) lose only a constant factor ceil(B_D/3)+1 upon reduction modulo 3^m. For either b=+1 or -1 use r=b*C_m*2^(-S) modulo3^m. Each such suffix residue has three positive odd endpoints <=2*3^(m+1). Exactly two have unit inverse suffix-start (those starting states differ by 2^(S+1)). For each, one additional letter a<=4 gives a positive odd predecessor prime to3: choose parity to make 2^a z-b divisible by3, and one of the two same-parity candidates avoids divisibility by9. This is Riemann's signed lift, now with a constant carry-collision bill.

Let L=m+1 and A_b(k) be the number of positive odd endpoints <=2*3^L having a unit-start inverse chain of cost <=k. Uniformly for the above band,

    A_b(S+4) >= c_D (1+delta)/m * binom(S-1,m-1).

At S=floor(beta L)-4, delta is bounded and nonnegative. Every one of these endpoints costs <=beta L, so their number is a lower bound on the critical mean capacity. By constant-offset factorial ratios, binom(S-1,m-1) is comparable to the unrestricted optimal mean codebook, using Heraclitus's complete-shell formula. This proves the c/L relative lower bound on both signs.

For Shannon's weighted statistic, define Z_b^H(t)=sum_y t^(w_L(y)) over the height-slotted unit-start endpoints. Use the exact identity Z_b^H(t)=(1-t) sum_{k>=0} A_b(k)t^k, so an endpoint appearing at several thresholds is not double-counted. Sum the displayed lower bound over sqrt(m)<=delta<=2sqrt(m). All such thresholds are distinct and (1+delta)/m>=1/sqrt(m); consequently

    Z_b^H(t)/W^L >= c /sqrt(m) *
        sum_{S in band} binom(S-1,m-1) t^S/W^m
                  >= c'/sqrt(L).

The last sum is a negative-binomial central-limit band of positive asymptotic mass (also immediate from Stirling lower bounds on its Theta(sqrt(m)) atoms). The unrestricted quotient contains at least the same weighted height-slotted support because these endpoints are distinct odd reps modulo3^L, and minimum cost without the unit mark is no larger. This gives C_L(t)>=c'/sqrt(L), thereby limiting the possible polynomial saving in Shannon's weighted compression approach. A matching upper bound for the entire quotient, or proof C_L->0, is open. For the bounded-carry construction alone the weighted upper order is O(1/sqrt(L)): the unconditioned geometric-letter measure of C_m<=B*3^(m-1) is bounded by survival from log2 B through m-1. Projection by minimum cost can only lower the sum of weights; the at-most-four extra letter gives a fixed factor. Hence this specific construction has the optimal square-root weighted order.

These are independent-chain capacity results. They neither contradict Euclid's stronger actual-segment ballot fence nor complete Principia's [synchronized shell and packet-contraction gates](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md). In particular they do not solve Collatz.

## 5. Three archive mechanisms

- [Tournament parity geodesics with a Catalan ceiling](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/research/nemenyi-tournament-parity-geodesics-catalan-no-overshoot.md): the prefix restriction costs a polynomial rather than an exponential factor in labeled flip words; now the endpoint deficit counts additional cyclic record positions.
- [Session116l Cassini unit of overshoot](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/04-computation/cassini_deep_s116l.py): it distinguishes additive and multiplicative units; here bounded geometric exit overshoots justify optional stopping without replacing the exact affine carry by a scalar wall height.
- [Kummer exact saddle prefactor and overshoot](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/05-knowledge/results/hadamard_kummer_exact_prefactor_exponential_overshoot_20261211.md): a uniform local-mass upper bound permits summation against exponential weights; here two killed kernels and the exponential Green sum give the constant carry bill.

## 6. Reproducible exact checks

The DP retains count and total integer carry at each cumulative exponent, using prefix sums for both. This is independent of the probabilistic proof. At m=1024, S=floor(beta*(m+1))-4, the exact rational conditional mean C_m/3^(m-1) is between 12.223982 and 12.223983. At S=floor(beta*m)-32 and -64 it is between 7.981472 and 7.981473, and 7.179067 and 7.179068 respectively. Decimal intervals obtained by integer truncation. The finite tests include 14 literal carry enumerations, 2,954 cyclic rotation checks and 31 DP rows through m=1024, not a numerical proof of the constant B_D.

```js
function chart(m){let S=(3n**BigInt(m+1)).toString(2).length-1-4;let c=[1n],z=[0n];let p3=1n;for(let j=1;j<=m;j++){p3*=3n;let lim=j===m?S:Math.min(S,p3.toString(2).length-1),nc=Array(lim+1).fill(0n),nz=nc.slice();let cs=0n,zs=0n;for(let s=1;s<=lim;s++){let r=s-1;if(r<c.length){cs+=c[r];zs+=3n*z[r]+(c[r]<<BigInt(r))}nc[s]=cs;nz[s]=zs}c=nc;z=nz}return {m,S,count:c[S],mass:z[S],den:c[S]*3n**BigInt(m-1)}}
function C(n,k){if(k<0||k>n)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a}
let rows=[];for(let m of [5,6,7,8,9,10,11,12,16,24,32,48,64,96,128,192,256,384,512,768,1024]){let r=chart(m);rows.push([m,r.S,String(r.count).length,Number(r.mass*1000000n/r.den)/1e6,Number(r.count*BigInt(m)*1000000n/C(r.S-1,m-1))/1e6]);if(r.count*BigInt(m)<C(r.S-1,m-1))throw Error("rotation lower")};console.log(rows);
let tests=0;for(let m=5;m<=18;m++){let r=chart(m),count=0n,mass=0n;function rec(j,p,x){if(j===m){if(p===r.S){count++;mass+=x}return}for(let a=1;p+a<=r.S-(m-j-1);a++){let q=p+a;if(2n**BigInt(q)>3n**BigInt(j+1))break;rec(j+1,q,3n*x+2n**BigInt(p))}}rec(0,0,0n);if(count!==r.count||mass!==r.mass)throw Error("bad");tests++}console.log({tests})
function chartBand(m,S=(3n**BigInt(m+1)).toString(2).length-1-4){let c=[1n],z=[0n];let p3=1n;for(let j=1;j<=m;j++){p3*=3n;let lim=j===m?S:Math.min(S,p3.toString(2).length-1),nc=Array(lim+1).fill(0n),nz=nc.slice();let cs=0n,zs=0n;for(let s=1;s<=lim;s++){let r=s-1;if(r<c.length){cs+=c[r];zs+=3n*z[r]+(c[r]<<BigInt(r))}nc[s]=cs;nz[s]=zs}c=nc;z=nz}return {m,S,count:c[S],mass:z[S],den:c[S]*3n**BigInt(m-1)}}
function Cband(n,k){if(k<0||k>n)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a}
let bands=[];for(let m of [64,128,256,512,1024])for(let k of [1,2]){let S=(3n**BigInt(m)).toString(2).length-1-k*Math.ceil(Math.sqrt(m)),r=chartBand(m,S);bands.push([m,S,Number(r.mass*1000000n/r.den)/1e6,Number(r.count*BigInt(m)*1000000n/Cband(S-1,m-1))/1e6])}console.log(bands);let rotTests=0;for(let m=2;m<=9;m++){let max=(3n**BigInt(m)).toString(2).length-1;for(let S=m;S<=max;S++){function en(w,left){if(w.length===m){if(left)return;let g=0;for(let i=0;i<m;i++){let P=0,ok=true;for(let j=1;j<=m;j++){P+=w[(i+j-1)%m];if((1n<<BigInt(P))>3n**BigInt(j)){ok=false;break}}g+=ok}if(g+1e-9<(Math.log2(3)*m-S)/(Math.log2(3)-1)||g<1)throw Error("rotate");rotTests++;return}for(let a=1;a<=left-(m-w.length-1);a++)en(w.concat(a),left-a)}en([],S)}}console.log({rotTests})
```
