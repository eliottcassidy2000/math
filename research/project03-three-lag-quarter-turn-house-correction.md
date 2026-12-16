# A quarter-turn phase correction to the three-lag Skolem root bound

This sharpens the [three-lag Project 03 example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fcff0c67b38c16b73a52927e878ba5e8c5cb889c/sources/project03-three-lag-root-interference.md), which in turn locates the characteristic-root input in [Lean M65044](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-03/src/P/M65044.lean#L9-L34). It does not change the downstream Skolem cutoff.

Put F(y)=(1+2y−y²)/4, let r_N be the largest modulus of z for which (2/z)^N F(2/z)=1, and set n=N+1 and a=(log 2)/2. For all sufficiently large N, the roots attaining r_N are a single conjugate pair and

    log(2/r_N) = a/n − (a²−b²+2ab)/(4 n³) + O(n^−4),

where the signed b in residues N mod 4 = 0,1,2,3 is respectively −π/4, −3π/4, 3π/4, π/4. In particular the continuous cosine envelope misses a genuine quarter-turn correction. If u_* is the log-radius from the continuous envelope, then

    log(2/r_N) − u_* = (b−a)²/(4n³) + O(n^−4).

The branch condition is **nearest to a**, not nearest to zero. For this fixture the labels happen to agree, but the distinction determines the leading radial cost.

## Proof

The modulus of F on the unit circle has unique maxima at ±i and nondegenerate quadratic falloff there, by the exact squared envelope in the cited source. Put y=i exp(w), and choose L(w)=log(F(i exp(w))/F(i)) near w=0. Direct differentiation gives L'(0)=1 and D=L''(0)=(1−i)/2. The phase branches solve

    N w + L(w) = a + i b,   b ∈ −Nπ/2−π/4+2π Z.

For each bounded b, contraction in an O(1/N) neighborhood gives a unique root, and Taylor expansion gives w=(a+ib)/n−D(a+ib)²/(2n³)+O(n^−4), uniformly on bounded b. To use this local expansion to pick the true house we must first exclude unbounded branch offsets.

Let h(u)=max_θ log|F(exp(u+iθ))| near u=0. The two maximizing branches persist smoothly, are conjugates, and are nondegenerate. Indeed this follows by the implicit function theorem on each angle near ±π/2 and compactness away from those angles. Their angles move O(|u|). The continuous envelope solves Nu_*+h(u_*)=0, with derivative N+O(1) locally. No root can have u=log|y|<0 because the unsigned bound gives 2≥|z|. A bounded-phase root has u,v=O(1/N). Its angular distance to the envelope maximizer on that circle is O(1/N), so its deficit in log modulus is O(N^−2) and u−u_*=O(N^−3). A minimizing root thus also has 0≤u−u_*=O(N^−3). Its angular deficit is O(N^−2) by the envelope equation, and the uniform nondegenerate falloff forces angular distance O(1/N). Thus up to conjugation it lies near i with |w|=O(1/N) and |b|=O(1).

Taking real parts of the expansion yields the claimed formula. Completing the square gives a²−b²+2ab=2a²−(b−a)². In each of the four discrete branch classes the stated b uniquely minimizes (b−a)² with a positive gap to the next candidate; the uniform error cannot reverse that decision for sufficiently large N. This also proves uniqueness up to conjugation.

For the continuous optimum one may permit any real b in the same local equation: Nu+log|F(i exp(w))|=0 is exactly its real part, and the imaginary part merely assigns that real b. The envelope minimizer is near i with bounded b by the preceding estimates. Conversely the branch b=a is available in the continuous problem. Completing the square now gives u_*=a/n−a²/(2n³)+O(n^−4). Subtraction proves the envelope cost formula.

More generally, at any isolated nondegenerate maximum on the unit circle with log derivative d real and D=α+iβ, α>0, the local candidate is

    u = a/(N+d) − [α(a²−b²)−2βab]/[2(N+d)³] + O(N^−4),
    b ≡ −N arg(y_0) − arg(F(y_0)) (mod 2π),

so nearest to −βa/α is the correct phase read. The expansion is local; with several maxima one compares their candidate radii rather than presuming one wins.

## Numerical sanity check (not used as proof)

```js
const add=([a,b],[c,d])=>[a+c,b+d], mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c],scale=([a,b],s)=>[a*s,b*s];
const F=y=>scale(add(add([1,0],scale(y,2)),scale(mul(y,y),-1)),1/4);
const L=([u,v])=>{const q=F([-Math.exp(u)*Math.sin(v),Math.exp(u)*Math.cos(v)]);return [Math.log(Math.hypot(...q))+Math.log(2)/2,Math.atan2(q[1],q[0])-Math.PI/4];};
const a=Math.log(2)/2;
for(let N=128;N<516;N++){const b=[-1,-3,3,1][N%4]*Math.PI/4,n=N+1;
 const f=c=>{let w=[a/N,c/N];for(let i=0;i<12;i++)w=scale(add([a,c],scale(L(w),-1)),1/N);return w[0];};
 if(!(f(b)<f(b-2*Math.PI)&&f(b)<f(b+2*Math.PI)))throw Error('phase');
 const approx=a/n-(a*a-b*b+2*a*b)/(4*n**3);
 if(Math.abs(f(b)-approx)*n**4>20)throw Error('coefficient');
}
console.log('388 phase checks; the proof supplies the global minimum and the asymptotic');
```
