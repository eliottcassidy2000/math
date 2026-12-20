# Five staircase reads can use a genuine quintic

The [exact four-read adaptive optimum](https://github.com/eliottcassidy2000/math/blob/da39ea09e0dfb2392b11cb43fd9ec83e49c64fd4/research/gilbreath-staircase-four-mixed-adaptive-exact-optimum.md) only sees singleton and triple terms. With a fifth read there is a new determinant, and an explicit feedback stencil achieves a leading total-variation slope of

    3/8 + (96731/44100) C + (128/81) C² = 1.5235350568…,
    C = 4/π²,

in units of the full one-active squared amplitude times |λ|/m. This is a certified lower bound for five reads, not an unrestricted five-read optimum. [Gauss](https://github.com/eliottcassidy2000/math/blob/af1d19da524f47fe08e5f94a121e67e3c67623b3/research/gauss-staircase-five-read-quintic-feedback.md), [Cauchy](https://github.com/eliottcassidy2000/math/blob/3bfaf35b2a7e5a01f1e44e789e2d19c764a9784f/research/cauchy-staircase-five-read-mixed-opening-reciprocal-area.md), and [Shannon](https://github.com/eliottcassidy2000/math/blob/22b3044e4d690c906042013052bd867d1c5c2cd0/research/shannon-staircase-five-read-nine-span-feedback.md) independently obtained the same slope.

## Why a fifth read changes the score

For a leaf denote the active signs y_a and inactive signs z_j. The [four-read cofactor rule](https://github.com/eliottcassidy2000/math/blob/03c04719a3dc57ac0866e78894217eddf88aae0d/research/euler-staircase-four-read-first-adaptive-gain.md) retains the singleton and AAI terms. The next possible first derivative uses exactly three active rows and two inactive columns. In the bulk, after the same sign choices, the derivative in the active block is the all-ones rank-one form, and the two cross columns have entries √C/(a−j), √C/(a−k). The coefficient is the square of the determinant of the three column vectors (one, first cross, second cross), with positive sign. One way to see the sign is to put the two cross columns in the first two coordinates by an orthogonal change of active basis: the two off-diagonal pairs contribute two minus signs, leaving the square of the derivative vector's third component. Thus the raw fifth-degree term is C² times a squared 3-by-3 determinant with columns 1, 1/(a−j), 1/(a−k), times the product of the five signs. No other terms occur with five names, since a first derivative removes one active row and column before matching the two off-diagonal sides. The same bounded-size local kernel estimate applies to the five-name cofactor (a fixed-degree polynomial in the entries).

## Witness and exact replay

Read active site 0, use its sign as the reference, then read −2. In the compact tree [site, agreement branch, disagreement branch], for each subsequent read the branch is its sign *relative to the first one*. The remaining four reads are

    [-2, [4, [-4,-5,-3], [2,3,1]], [-1, [1,-5,2], [-4,-3,-5]]].

All 16 reference-positive leaves can be evaluated exactly. Each reciprocal has odd denominator dividing 315. The replay computes the coefficient triple over 315^4 and certifies each leaf sign with rational bounds on C. Divide the signed sum by 32 (16 leaves and the factor one half from TV). Complementing all observed signs negates the first-order score, so the other 16 leaves have the same absolute average.

```js
const T=[-2,[4,[-4,-5,-3],[2,3,1]],[-1,[1,-5,2],[-4,-3,-5]]],q=315n,den=100000n,L=40528n,U=40529n;
const S=[0n,0n,0n];let checks=0;
function score(K){const A=K.filter(([i])=>i%2===0),I=K.filter(([i])=>i%2!==0);
let a=A.reduce((t,[,s])=>t+s,0n),b=0n,c=0n;const h=(x,y)=>q/BigInt(x-y);
for(const [j,z] of I)for(let i=0;i<A.length;i++)for(let l=i+1;l<A.length;l++)b-=(h(A[i][0],j)-h(A[l][0],j))**2n*A[i][1]*A[l][1]*z;
if(A.length===3&&I.length===2){const [x,y,z]=A.map(e=>e[0]),[j,k]=I.map(e=>e[0]);
const d=(h(x,j)-h(z,j))*(h(y,k)-h(z,k))-(h(x,k)-h(z,k))*(h(y,j)-h(z,j));c=d*d*K.reduce((t,[,s])=>t*s,1n);}
return [a*q**4n,b*q*q,c];}
function leaf(K){const a=score(K), lo=[den*den,L*den,L*L], hi=[den*den,U*den,U*U];
const lower=a.reduce((s,x,i)=>s+x*(x>=0n?lo[i]:hi[i]),0n), upper=a.reduce((s,x,i)=>s+x*(x>=0n?hi[i]:lo[i]),0n);
if(lower>0n||upper<0n){const s=lower>0n?1n:-1n;a.forEach((v,i)=>S[i]+=s*v);}else throw Error("undecided sign");checks++;}
function rec(t,K){const [i,...r]=Array.isArray(t)?t:[t];[1n,-1n].forEach((s,j)=>{const Q=[...K,[i,s]];if(r.length)rec(r[j],Q);else leaf(Q);});}
rec(T,[[0,1n]]);const D=32n*q**4n;
if(checks!==16||S[0]*8n!==3n*D||S[1]*44100n!==96731n*D||S[2]*81n!==128n*D)throw Error("slope");
console.log(S.map(String));
```

The new term is necessary for this slope calculation; retaining only the four-read surrogate polynomial would omit the C² contribution. This is a local fixed-read staircase result, not a statement about the prime-gap sequence.
