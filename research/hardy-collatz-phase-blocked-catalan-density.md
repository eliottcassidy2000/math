# Adjacent phase gates give a 1.683% Collatz high-band quota

For every sufficiently long hypothetical nontrivial positive Collatz cycle, at least **1.683%** of its odd sites are at or above twice its minimum. This is a shape constraint, not an exclusion of cycles or a finite period computation.

This strengthens the [phase-gated Catalan estimate](https://github.com/eliottcassidy2000/math/blob/c2fbc24e963d016328cc183b3d05e36516e4d562/research/collatz-long-cycle-phase-gated-excursion-density.md) with two local changes: gate the *second* rise too, and disallow simultaneous starts at adjacent positions.

## Counting fixed phase words

Use that estimate's notation: k odd sites, minimum m, t odd steps in a trimmed window starting in band zero. Write beta=log_2(3), alpha=beta-1. For m>=k and t=O(log k), the rank of phase cuts is unchanged by affine carry, as shown in the cited estimate using the [two-logarithm bound in Simons–de Weger, Lemma 12](https://math.deweger.net/papers/%5B35a%5DSidW-3n%2B1-v1.44%5B2010%5D.pdf#page=10). Thus the t+1 ideal cells suffice. At fixed phase the differences d_i are a mechanical word in 1 and 2. Any consecutive L-symbol block has alpha*L+O(1) twos, with error strictly below one. In particular there is no 11 and no 222. A rise requires d_i=2, since the physical halving exponent from band b to c is d_i+b-c>=1.

Put z=1/36 and C=sum Cat_j z^j. A place with d_i=2 can start a complete high run, or not, at cost at most C. If followed by d_(i+1)=1 then a complete run with at least two high sites begins with heights 1,1: it cannot rise from the first high site or fall and stay high. Delete its first high site. This injects those shapes into the unrestricted complete runs with one fewer high site. Including runs of length one and the empty choice, the cost is at most B=1+z*C.

Split the twos into maximal blocks. For 22 followed by 1 the independent cost is at most C*B, but both neighboring starts cannot happen: at the second start the first run has already put that site in the high band. Delete at least the product of the two length-one choices, of weight z^2, for U=C*B-z^2. Ignoring all further overlap is an upper bound. The number of 22 blocks is (2alpha-1)t+O(1) and of singleton 2 blocks is (2-3alpha)t+O(1), because every 1 separates two maximal blocks except at endpoints. An incomplete phase block at the right costs only a constant. A last unclosed high run is charged separately by C(2z), including the terminal band weight. The completed-run bound is therefore O(F^t) with F=U^(2alpha-1) B^(2-3alpha). When m<k use F=C without any phase restriction.

## Putting the smaller factor into the cycle bound

In the cited estimate's first-low trim, replace C^alpha by F. For d=floor(e*r), e=0.016831, the bound on terminal-weighted itineraries of the trimmed length t=r-j, given j leading highs, is O((t+1)F^t z^(-(d-j))). The one-cut terminal count is at most 4(t+1)/3+2^b*m/3^(t+1) in final band b. Consequently summing the trim lengths costs only the geometric factors with ratios z/F and 3z/F, both <1. Writing s for the high-site count gives

    k <= (r+1)s/(d+1) + O((r+1)^2 exp(eta*r)(1+m/3^r)),
    eta = log F - e log z.

For m>=k the two-logarithm estimate and cycle log identity give m=O(k^14.3). The strict numerical inequality eta<log(3)/14.3 allows r=ceil(A log k), 13.3/(log(3)-eta)<A<1/eta. For m<k choose r=ceil(log k), since eta<log(3) and eta<1 with F=C. The error is o(k) in either case and s/k>=e-o(1), which implies the stated 1.683%.

This is an overlapping-window analogue of the old comparison-mark distinction: counting allowed single starts does not count allowed pairs of starts. The remaining gains available from this argument are in longer internal rise patterns and overlap across the boundaries of the 2 and 22 blocks.

## Exact constant check (JavaScript)

```js
const S=10n**34n,N=140n;
function logs(a,b){const p=a-b,q=a+b;let v=0n;
for(let j=0n;j<N;j++){const d=2n*j+1n;v+=2n*S*p**d/(d*q**d);}
const d=2n*N+1n,n=2n*S*p**d,g=d*q**(d-2n)*(q*q-p*p);
return [v,v+N+(n+g-1n)/g];}
const [L2,U2]=logs(2n,1n),[L3,U3]=logs(3n,1n),[,U36]=logs(36n,1n);
const Q=1000000n,A=1029438n;
if(A*A+36n*Q*Q>=36n*A*Q)throw Error("Catalan bound");
const B=36n*Q+A,D=36n*Q;
const [,UB]=logs(B,D),[,UU]=logs(A*B*1296n-D*Q,1296n*Q*D);
if(2000000n*U3>=3169926n*L2||3000000n*L3<=4754887n*U2)throw Error("block frequencies");
if(143n*(169926n*UU+245113n*UB+16831n*U36)>=10000000n*L3)throw Error("entropy");
if(U36*16831n+logs(A,Q)[1]*Q>=Q*L3)throw Error("small min");
console.log("certified");
```
