# Erdős #367: asymmetric Pell endpoints give the cubic two-site exponent 3/2 with a logarithm

Write B₃(N) for the product of the full prime powers p^e∥N with e≥3. There exist infinitely many N with

    B₃(N) B₃(N+1) ≫ N^(3/2) log N.

This adds a logarithm at the known cubic exponent 3/2 on two sites. The [earlier three-site uniform odd construction](https://github.com/eliottcassidy2000/math/blob/232ea7813ece4c25ebaccac1d43f5c95b3f855eb/research/erdos367-log-gain-on-an-already-full-neighbor.md), gave a logarithm but only 13/9 at r=3; the [existing cubic result and its X₀(3) Pell conic](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-09-000004&version=1) already give the exponent 3/2 without this extra factor. Our even-t branch is exactly that published conic (see below). The shifted-endpoint derivation avoids the [symmetric Laurent obstruction](https://github.com/eliottcassidy2000/math/blob/cae4f7d6520a564837ddf4f658f47c5634b68a16/research/erdos367-odd-pell-laurent-residue-obstruction.md) by changing the two endpoints, not by inserting poles at the old ones. It is not an upper bound, does not cover all odd thresholds, and does not settle [the unrestricted #367 statement](https://github.com/google-deepmind/formal-conjectures/blob/052e41081fc7cd924311c33dbde51b56b2d6dd40/FormalConjectures/ErdosProblems/367.lean).

## The asymmetric cancellation

Let a=2+sqrt(3), so a²−4a+1=0. Use endpoints z=1 and z=−a instead of ±1. The middle coefficient of (z−1)²(z+a)² is then a²−4a+1=0, precisely the coefficient whose nonvanishing forced a Laurent residue in the symmetric argument. We can avoid integration entirely by observing the polynomial identity

    (z+a)³(z−a^(−1)) − (z−1)³(z+a²) = 6(a²−1)z².

For integer t≥1 write a^t=X_t+Y_t sqrt(3) and set
    V_t = (a^t+a^(1−t))/(a+1),
    W_t = (a^t−a^(1−t))/(a−1).
All four sequences are integers by the recurrence U_(t+2)=4U_(t+1)−U_t, with initial pairs (1,2), (0,1), (1,1), and (−1,1), respectively.

Evaluate the identity at z=a^(2t) and divide by 6(a²−1)z². Using a+a^(-1)=4 gives
    N_t     = 4 Y_t³ X_(t−1),
    N_t + 1 = V_t³ W_(t+1).
For example N_t=4,512,94500,18264064 for t=1,2,3,4. For the first formula use (z−1)/a^t=2sqrt(3)Y_t and (z+a²)/a^t=2aX_(t−1). For the second use (z+a)/a^t=(a+1)V_t and (z−a^(-1))/a^t=(a−1)W_(t+1)/a. This produces actual consecutive integers with the two cube marks; no denominator clearing or integrality subsequence is needed. Since N_t is of order a^(4t) and Y_t,V_t are of order a^t, the cube product alone is of order N_t^(3/2).

For precise comparison to the published conic, set x=V_t and y=X_(t−1)/2. The recurrences give Y_t=2(x−y) and W_(t+1)=9x−8y. When t is even, y is integral, and (x,y) starts at (3,1) and obeys (x,y)→(19x−16y,6x−5y) as t advances by two. This follows from the recurrence of trace 14 for the even subsequence and its first two values (3,1),(41,13). The two formulas therefore coincide with the public X₀(3) identity on that branch. On odd t, y is half-integral but both N_t and its marked cubes are still actual integers by the formulas above. The lift below uses this odd branch.

## Independent seven-adic lift at the first site

On t≡3 mod 8, X_(t−1)≡0 mod 7 and Y_t≡1, V_t≡4 mod 7. Indeed a⁸≡1 mod 7 and the base readings are X₂=7,Y₃=15,V₃=11. Moreover
    a⁸ = 18817 + 10864 sqrt(3) ≡ 1 + 5·7 sqrt(3) mod 49.
The binomial theorem gives a^(8·7^(j−1))≡1+5·7^j sqrt(3) mod 7^(j+1), j≥1. For t≡3 mod 8 its scalar update on a^(t−1) when adding b·8·7^(j−1) to t is 4b·7^j modulo 7^(j+1), since a^(t−1)≡a²≡4sqrt(3) mod 7. Thus a unique b∈{0,…,6} lifts any selected j-digit zero to (j+1) digits without changing the cube residues. Starting at t=3 gives t_j≤3+8(7^(j−1)−1) and v₇(X_(t_j−1))≥j. The chosen indices are unbounded because X_(t−1)>0 at every fixed positive t.

For j≥3, the marked cube factors are 7-coprime, so B₃(N_t)B₃(N_t+1) is at least 7^j Y_t³ V_t³. With t=t_j the size bound on t_j gives 7^j≫log N_t. This yields the claimed logarithm on only two sites.

## Exact replay (JavaScript)

```js
const req=b=>{if(!b)throw Error('check failed')};
const X=[1n,2n],Y=[0n,1n],V=[1n,1n],W=[-1n,1n];
for(let t=2;t<=61;t++)for(const U of [X,Y,V,W])U[t]=4n*U[t-1]-U[t-2];
for(let t=1;t<=60;t++)req(V[t]**3n*W[t+1]===4n*Y[t]**3n*X[t-1]+1n);
function pell(exp,m){
 const mul=([x,y],[u,v])=>[(x*u+3n*y*v)%m,(x*v+y*u)%m];
 let a=[2n,1n],x=[1n,0n];while(exp){if(exp%2n)x=mul(x,a);a=mul(a,a);exp/=2n;}return x;
}
let t=3n,step=8n,m=7n;
for(let j=1;j<=24;j++){
 req(pell(t-1n,m)[0]===0n && pell(t,7n)[1]===1n && t%8n===3n);
 const [x,y]=pell(t,7n),[u,v]=pell(t-1n,7n);
 // V_t=(a^t+a^(1-t))/(a+1), where a+1=3+sqrt(3).
 req((x+u)%7n===12n%7n&&(y-v+7n)%7n===4n);
 const next=[];
 for(let b=0n;b<7n;b++)if(pell(t+b*step-1n,m*7n)[0]===0n)next.push(t+b*step);
 req(next.length===1);t=next[0];step*=7n;m*=7n;
}
console.log('60 exact consecutive pairs and 24 independent seven-adic lifts');
```
