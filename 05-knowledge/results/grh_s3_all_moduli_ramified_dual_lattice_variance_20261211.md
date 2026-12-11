# Overnight checkpoint: exact S₃ coefficient variance for every modulus

The [discriminant −23 signed variance](grh_s3_cubic_theta_dual_packet_variance_20261210.md) extends from odd moduli prime to 23 to **all** moduli. The same constant survives even and ramified conductors, but ramified additive frequencies use a different dual lattice. This is unconditional for the signed theta coefficients, not for prime packets or their fixed Type II term; it is not GRH.

Let a(n)=(r_q0(n)−r_q1(n))/2 for q0=x²+xy+6y² and q1=2x²+xy+3y². Fix w smooth and compactly supported in (0,∞), and set S_c(X;Q)=Σ_(n≡c mod Q) a(n)w(n/X). Uniformly for every integer Q with X^(1/2+ε)≤Q≤X^(1−ε),
```
Σ_(c mod Q) |S_c|² = (κ+o(1)) X ∫ |w|².
```
Here κ is the positive residue of the coefficient square-mean series already evaluated in the preceding note. For Q divisible by 23, exactly a fraction 1/23 of this leading variance lies in classes divisible by 23. The other 22/23 lies in the unit classes at 23 with quadratic character +1; the character −1 classes are identically zero. For Q=23^j this gives the full unit-only asymptotic as well.

## A Gauss sum that works through both singularities

For either integral form q, let M be its integral bilinear matrix, M=[[2,1],[1,12]] or [[4,1],[1,6]], with determinant 23. Write
```
G_q(s,ξ;d)=Σ_(x mod d) e_d(s q(x)+ξ·x),   (s,d)=1.
```
The two G_q(s,0;d) are equal by the [integral local norm isometry](grh_s3_cubic_theta_type_i_exact_cancellation_20261210.md). Denote their common value G(s;d). Its squared magnitude is d² gcd(23,d). To see this, translate one variable in the squared sum; orthogonality leaves the radical ker(M mod d), which has size gcd(23,d) since M has Smith factors 1,23. For any h in this radical, q(h) is zero modulo d: at odd prime powers this follows from 2q(h)=hᵀMh; at powers of two, M is invertible so h is zero. Thus there is no alternating phase left on the radical. A translation by a radical element forces G_q(s,ξ;d)=0 unless ξ is in im(M mod d). On the image, complete the square by choosing M k≡ξ mod d, giving G(s;d) e_d(−s^(−1) q(k)). This argument does not divide by 2 modulo an even modulus.

Let J(x,y)=(−y,x). We have q(J M k)=23 q(k), by the adjugate relation for q. If 23 does not divide d, every ξ participates and q(k)≡ q(Jξ)/23 mod d, even when d is even. If 23 divides d, precisely the integer covectors ξ∈M Z² participate, because d Z²⊆M Z². Hence there is one unique integral k for each participating ξ; both the Fourier transform and the additive phase now read q(k) on that sublattice.

## Poisson and Parseval

Let the Euclidean radial transform of w(|x|²) be W(|ξ|²), with Fourier convention e^(−2πi x·ξ); thus ∫|W|²=∫|w|². Put N_d=23 if 23∤d and N_d=1 otherwise. Applying Poisson to the additive norm twist at primitive s/d yields the exact signed shell formula
```
Σ_n a(n) w(n/X) e_d(sn)
 = η(s,d) · [2X/(sqrt(N_d)d)] Σ_n a(n) W(4Xn/(N_d d²)) e_d(−u_d s^(−1)n),
u_d ≡ 23^(−1) mod d if 23∤d, and u_d=1 otherwise,
|η(s,d)|=1.
```
For d=1 take the phase as trivial. In the nonramified case the space transform has prefactor 2X/(sqrt(23)d²), and the Gauss magnitude is d. In the ramified case the magnitude is d sqrt(23) but the permitted covectors have q(Jξ)=23q(k). This shortens the shell by 23 and increases the squared prefactor by 23. The zero shell cancels between the two forms. Signs inside the shell remain the original a(n).

Parseval in c gives 1/Q times the sum of squared twists over all exact additive conductors d|Q. Write Y_d=N_d d²/(4X). For d>X^(1/2+ε/2), truncate the dual sum at T_d=Y_d X^(ε/2)≪d X^(−ε/2), with rapid-decay errors negligible to arbitrary order. Inversion and the unit u_d permute the primitive residues; η disappears before averaging. For the truncated coefficients u_n=a(n)W(n/Y_d), the unit average is (φ(d)+O(τ(d)T_d))Σ|u_n|²: expand the unit condition by Möbius inversion, use exact diagonal orthogonality when d/e≥T_d and bound the remaining error per e by O(T_d)Σ|u_n|². The signed square mean is asymptotic to κY_d∫|W|², uniformly since Y_d tends to infinity on these conductors. Therefore the leading contribution of each large conductor is exactly κX φ(d)/Q times ∫|w|², with no loss at 2 or 23. For smaller conductors, full additive orthogonality and rapid decay give O_w(dY_d) for the dual square average: the total smooth weight in a class mod d is bounded (Y_d≪d) and Σ_{n≤u}|a(n)|²≪u. After normalization this costs O(Xd/Q); the total is o(X) by the power gap and divisor bound. Finally Σ_(d|Q)φ(d)=Q.

## The classes carrying the ramified variance

At 23 the inertia in the S₃ splitting field is a transposition (simple tame discriminant exponent one). Its normalizer is itself, so decomposition equals inertia; the invariant line has Frobenius eigenvalue one. Hence a(23n)=a(n), even when 23 already divides n. Equivalently this is the Euler factor (1−23^(−s))^(−1). The entire variance in c≡0 mod23 is therefore the all-class variance at (X/23,Q/23), giving fraction 1/23 by the just-proved result (use ε/2 after rescaling). A unit represented by q0 is a square mod23, by completing the square; q1 has the same local supports. This proves the claim about the remaining variance. There are (11/23)Q eligible unit classes at 23, so their asymptotic mean square is 2κX/Q times ∫|w|², not κX/Q.

## Finite check of the local transform

The following independently checks 300 Gauss identities, with one finite-field image check rather than floating trigonometry. For each d choose a prime l≡1 mod d and a primitive d-th root in F_l. These are finite checks of the formulas, not a replacement for their proof.
```javascript
const run=()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a;
const isprime=n=>{for(let i=2;i*i<=n;i++)if(n%i===0)return false;return n>1;};
const primes=n=>{let a=[];for(let p=2;p<=n;p++)if(n%p===0&&isprime(p))a.push(p);return a;};
let checked=0;
const q=[(x,y)=>x*x+x*y+6*y*y,(x,y)=>2*x*x+x*y+3*y*y];
for(const d of [2,4,8,12,23,46,69,92,529]){
 let l=d+1;while(!isprime(l))l+=d;
 const mod=(n,m)=>((n%m)+m)%m;
 const pow=(a,n)=>{let v=1;for(;n;n>>=1,a=a*a%l)if(n&1)v=v*a%l;return v;};
 let j=2;const p=primes(d);while(p.some(f=>pow(j,(l-1)/f)===1))j++;
 const R=pow(j,(l-1)/d),E=Array.from({length:d},(_,i)=>pow(R,i));
 const F=(h,s,u,v)=>{let z=0;for(let x=0;x<d;x++)for(let y=0;y<d;y++)z=(z+E[mod(s*q[h](x,y)+u*x+v*y,d)])%l;return z;};
 const inv=a=>{let b=1;while(mod(a*b,d)!==1)b++;return b;};
 for(const s of [1,-1,5].filter(k=>gcd(Math.abs(k),d)===1)){
   const G=F(0,s,0,0);if(G!==F(1,s,0,0)||G*F(0,-s,0,0)%l!==d*d*gcd(d,23)%l)throw Error('center');
   for(let h=0;h<2;h++){
    const [A,C]=h?[4,6]:[2,12];
    for(const [x,y] of [[0,0],[1,0],[0,1],[1,1],[-2,3]]){
     const u=A*x+y,v=x+C*y,phase=mod(-inv(s)*q[h](x,y),d);
     if(F(h,s,u,v)!==G*E[phase]%l)throw Error('supported');
     checked++;
    }
    if(d%23===0){if(F(h,s,1,0)!==0)throw Error('off image');checked++;}
   }
 }
}
return checked;};
console.log(run());
```
