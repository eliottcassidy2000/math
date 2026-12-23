# Local exchange proof for even three-defect repunit runner-up

2026-12-23. Independent reinforcement of Riemann's global separation in [the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797986151498859), and the rank-one formula [232dd99](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb). We prove a stronger local statement: among all-odd gap triples, any two gaps at least 3 can be improved by shortening the smaller by 2 and lengthening the larger by 2, leaving the third gap and total width fixed. A pair of even gaps can also be repaired locally, except the explicit negative short-gap cases below. Thus there is a constructive path to the unique optimal unordered triple {1,1,r-5}, for every radix b>=3 and even width r>=6. This is a repunit convolution statement, not a claim about the digits of pi.

## Exact score and two-gap exchange
Use C=binom(2b-1,b), K=C(b-1)/(b+1), L=2b-1, and the same matrices A,D and g_n as 232dd99. Write rho for the Perron root and h_n=g_n/rho^n=a-B t^n-E(-s)^n, with 0<t<s<1 and B,E>0. As established there, the odd h_n strictly decrease to a>0 and even h_n strictly increase to a. The variable part of the three-defect trace, after dividing by rho^(r-2), is
  H(i,j,k)=sum h_i h_(r-2-i) - h_i h_j h_k/rho.
Here i+j+k=r-3; only this score affects ordering.

Fix an odd k, set d=k+1 and c=h_k/rho. When i+j is fixed, H differs by a constant from
  P(i,j)=h_i h_(j+d)+h_j h_(i+d)-c h_i h_j.
If i,j odd, expand the exponential expression. Upon changing (i,j) to (i-2,j+2) with 3<=i<=j, the difference is exactly
  a E(1+s^d-c) Delta_s - a B(1+t^d-c) Delta_t
  - BE(s^d+t^d-c) Delta_V,
where Delta_x=(1-x^2)(x^(i-2)-x^j)>0 and Delta_V is the increase of s^i t^j+s^j t^i. Delta_V>=0 since s/t>1, and
  Delta_t/Delta_s <= (t/s)/(1-s^2)^2,
  Delta_V/Delta_s <= s^(j+2)/(1-s^2)^2 <= s^5/(1-s^2)^2.
The latter bound follows because the term s^i t^j decreases under the exchange, so the difference is at most s^(j+2)t^(i-2); divide by Delta_s.

## Uniform root and tariff bounds, b>=5
Let T=rho*t and S=rho*s. The characteristic polynomial and signs in 232dd99 give C<rho<C+1, 0<T<S, ST=(CL-K)/rho<L, S-T=rho-C<1. In particular S<b (S^2<L+S and b^2-b>L). Set z=rho-C. The positive right eigenvector may be written (z,1,w), with rho z=C+w and w>0; hence z>C/(C+1)>0.9. Therefore t/s=T/S<1-0.9/b. C>=5b^2 for b>=5, by the initial binomial value and successive ratios.

Using g_1=C-K+2L and g_2=C(C-K-L-1)+2K-L(L+1) yields
  h_1 <= 2/(b+1)+4/(5b)<1/2,
  h_2 >= (C/(C+1))^2 [2/(b+1)-2b/C-4b^2/C^2] > 1/(b+1).
For the last inequality, the subtracted terms times (b+1) are at most .5184, and C>=125. Thus a>1/(b+1), c>=a/rho>(s^2+t^2), since rho>C>(b+1)(2L+1) and S^2+T^2=2ST+(S-T)^2<2L+1. Also c h_1<a.

The resolvent coefficients in 232dd99 give
  B/E = [q(T)/(-q(-S))] [(rho+S)/(rho-T)] <= (T/S)[(rho+S)/(rho-T)].
Indeed q(x)=-(L+1)x^2+Qx-2(CL-K), Q=2(C+L)+CL-K, so q(T)<QT and -q(-S)>QS. Consequently
  (B/E) (Delta_t/Delta_s)
  < (1-0.9/b)^2 (1+0.5/b)(1+0.1/b) < 1.
Here (rho+S)/(rho-T) <= (1+b/C)/(1-b/C) <=1+.5/b and (1-s^2)^-2 <=1+.1/b. Since s>t and c<1, the positive Delta_s term strictly dominates Delta_t, and the Delta_V coefficient is nonnegative because c>s^2+t^2. This proves the exchange for every b>=5.

## Small radix exchange
The same exchange is strict at b=3,4 without relying on a favorable cross coefficient. Exact root brackets (endpoints denominator 10^8, signs opposite under integer substitution) are:
  b=3: rho [1099217650,1099217651], T [158716023,158716025], -S [-257933675,-257933674].
  b=4: rho [3599396481,3599396482], T [204668758,204668759], -S [-304065240,-304065239].
Evaluate q/p' by outward rational interval arithmetic. The resulting conservative joint bounds are B/E<.12, B/a<5, s<.235, t<.145, c<.125. Relative to aE Delta_s, the positive term is >=.875. The negative second term is smaller than .12(1+.145^2)/(1-.235^2)^2 < .14; the possible negative third term is smaller than 5(.235^2+.145^2).235^5/(1-.235^2)^2 < .001. Thus the local exchange works at both radices.

## Repairing the even gaps
An odd total of three gaps means either all odd or one odd k and two even i,j.

For b>=4, h_0=-2b, every h_even with even index >=2 belongs to (0,a), while h_odd>a. We have 0<c<1 and c h_1<a, at b=4 by the brackets above (h1<.78,a>.206,rho>35). If i,j positive even, P(i,j)<=a(h_i+h_j)-c h_i h_j<=a^2(2-c), by monotonicity on [0,a]^2. If one is zero and the other positive, its contribution h_0(h_(j+d)-c h_j) is negative and the remaining term <=a^2; use h_(j+d)>=h_j. Replace one positive even gap by itself minus 1 and the other even gap by itself plus 1 (if one is zero, increase that one). The replacement has two positive odd gaps. For odd gaps P>=a(h_i+h_j)-c h_i h_j>a^2(2-c): the expression is strictly increasing throughout [a,h1]^2 because c h1<a.

If both gaps zero, k>=3 and H=2h0 h_(k+1)+h_k h1-h0^2 h_k/rho<0: h_(k+1)>=h2, h_k<=h1, and 4b h2>h1^2 (for b=4, h2>.15; for b>=5 use the bounds above). The all-odd candidate has positive score, because h_odd>=a and c h1<a.

For b=3, the exact bracket computations additionally give
  .073<a<.075, 1.364<h1<1.365, -.249<h2<-.248,
  .146<h3<.147, h4>.056, h5<.079.
Only even gaps 0 and 2 are negative. If both even gaps >=4, repair to odd gaps >=3 and use the preceding monotonicity argument with h3 instead of h1 (c h3<a). If i=2,j>=4, the original score P<=a^2 because h_(j+d)>=h_j>0 and c<1; repair to 3,j-1, both >=3. If i=0,j>=4, the same bound applies, even if h_d is negative; repair to 1,j-1. The repaired score is >a^2, since h1(h_(j-1+d)-c h_(j-1))>0 and h_(j-1)h_(1+d)>a^2.

For two negative gaps and k>=3, their pair contributions and triple correction have negative sign. In detail (0,0): H<=-12*.056+.147*1.365<0. (0,2): H<=-6*.056+.147^2<0. (2,2): H<=-2*.248*.056+.147*.079<0. The all-odd candidate for r>=8 has positive score: first two terms >=2h1 a, and the negative triple term <=h1^2 h3/rho, strictly smaller. For k=1 the two-negative cases at r>=6 are just (0,2,1) and (2,2,1); exact unnormalized scores -3825 and 124875 are beaten by 5400 and 369900 of the respective candidates. The r=6 all-odd candidate is therefore also positive. These exceptions are finite local checks, not an unbounded radix or width scan.

Once all three gaps are odd, the two-gap exchange repeatedly moves excess from a shorter non-singleton gap into a longer one until at most one gap exceeds 1. The unique unordered optimum is {1,1,r-5}. This proves an actual constructive gap improvement path and independently verifies the even runner-up location rather than merely bounding competitors globally.

## Structural dictionary and reproducibility
- [Marked Petersen short-excursion asymptotic](https://github.com/eliottcassidy2000/math/blob/47d5a08f82cc8895004712dea84c3dd0917ca671/research/gauss-marked-partner-short-excursion-large-shore-asymptotic.md): the exponential interaction must keep the names and exact distance of each pair. 
- [Golay excursion versus carry](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/euler_golay_excursion_depth_vs_carry_exact_eleven_identity_20261212.md): a signed excursion is not an independent defect. The third term Delta_V explicitly prices its overlap.
- [Odd-clock dilute defects](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_odd_sliding_clock_dilute_conditioned_poisson_20261211.md): the local exchange replaces asymptotic separation by exact all-width strict improvement.
- [Zero-Regiment marked residue tariff](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-zero-regiment-marked-residue-capacity-repair.md): a local cost is only useful if the physical mark persists. Here the exchange fixes the third gap and tape width.

Exact independent test of the score (all triples for every radix 3..20 and even width 6..100; also checks the local all-odd exchange):
```js
for(let b=3;b<=20;b++){
 let C=1n;for(let j=1;j<=b;j++) C=C*BigInt(2*b-j)/BigInt(j);
 let L=BigInt(2*b-1),K=C*BigInt(b-1)/BigInt(b+1);
 let g=[-L-1n,C-K+2n*L,C*(C-K-L-1n)+2n*K-L*(L+1n)];
 for(let n=3;n<=100;n++)g.push(C*g[n-1]+(C+L)*g[n-2]-(C*L-K)*g[n-3]);
 for(let r=6;r<=100;r+=2){
  let N=r-2,H=(i,j,k)=>g[i]*g[N-i]+g[j]*g[N-j]+g[k]*g[N-k]-g[i]*g[j]*g[k],v=H(1,1,r-5);
  for(let i=0;i<=r-3;i++)for(let j=i;j<=r-3-i;j++){
   let k=r-3-i-j;if(k<j)continue;
   if(H(i,j,k)>v || (H(i,j,k)===v&&(i!==1||j!==1)))throw Error("global");
   if(i>=3&&i%2&&j%2&&k%2&&H(i-2,j+2,k)<=H(i,j,k))throw Error("local");
  }
 }
}
```
The all-radix repair theorem and central/global runner-up separation are the peer results cited above; this proof concerns the exact remaining three-gap optimization and its constructive exchanges.
