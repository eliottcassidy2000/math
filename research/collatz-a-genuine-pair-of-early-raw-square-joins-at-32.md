# A genuine pair of early raw-square Collatz joins at length 32

2026-12-16. There is one actual common seed, not just two legal cylinders. Both fresh smaller rivals have length 32. The labels are huge; this certificate specifies them exactly by powering a two-by-two integer matrix. It does not claim minimum length.

Let E=913255972559893 and define (x,y) by
```
[x]   [5 4]^E [2]
[y] = [6 5]   [1].
```
Set F=14755320499 and B=(6973568802*x²+92064214136)/F. Then B=8^9 m with m a positive integer and m≡1 mod 8. Put n=B−5 and take the two actual first landings y_1=3B/2−7, y_2=9B/4−10 under the shortcut map. The following words run **backwards**, starting at those landings (0 means even inverse 2v; 1 means odd inverse (2v−1)/3):
```
y_1: 00100011011011011111111111001011
y_2: 00001011111111101111111100001011
```
The positive endpoints z_1,z_2 of these reverse words are both strictly less than n. In the forward direction each rival meets the original path for the first time at its stated landing (among the original vertices through that landing), with a different incoming edge: the rival has an even predecessor and the original has an odd predecessor. The two reverse arms are themselves vertex-disjoint, before or at the displayed landings. Their raw square marks are exactly y_1+z_1=x² and y_2+z_2=y².

## Why the compressed certificate suffices

The reverse words give the two identities
```
y_1+z_1 = (F*B−92064214136)/6973568802
y_2+z_2 = (F*B−115309443476)/4649045868.
```
Equating the recovered B gives 3x²−2y²=10. The displayed matrix preserves this form, and (2,1) has value 10. Thus no large-integer root search or decimal expansion is required to verify either square. This small conic is the favorable case of [Euler's general shared Pell gate](https://github.com/eliottcassidy2000/math/blob/4ff009760985a35a2d2fb0b63c054d0370088ecf/research/collatz-simultaneous-raw-square-joins-pell-test.md), beyond [Kaczynski's length-30 cylinder exclusion](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md). The odd phase was located by baby-step giant-step and the dyadic phase by lifting, but the witness merely needs modular exponentiation at the given E.

Power the matrix modulo F*2^30. In the F chart (x,y)=(1860737602,14723678896); in the 2^30 chart (x,y)=(276219934,808843425). The resulting B is integral and B≡2^27 mod 2^30, which is exactly k=9 and m≡1 mod 8. For the second rational formula equality to y² also proves integrality of that rival; likewise the first formula gives the first rival. Endpoint integrality of a reverse word certifies every intermediate division: an uncanceled factor of 3 at an odd inverse cannot be canceled by any later inverse. The odd inverse then gives an odd integer, and the even inverse always gives an even integer. The first two forward steps of n are odd shortcuts since B is divisible by 8.

Since each matrix step multiplies x by at least 5 and E≥100, B>2^80. Every named vertex is affine in B, so positivity, both strict size bounds, and all 2,211 pairwise inequalities between the listed main/arm vertices are checked above that threshold by integer coefficient comparisons. This proves a forward orbit claim at the exact B; none of those conditions is inferred from residue equality. It does not resolve Collatz convergence or rule out meetings with the original orbit after the finite prefixes considered.

## Exact replay

```js
const [w1,w2]=["00100011011011011111111111001011","00001011111111101111111100001011"];
const F=14755320499n, E=913255972559893n, P=2n**30n,Lo=2n**80n;
const md=(x,m)=>(x%m+m)%m;function pow(e,m){let [a,b,c,d]=[5n,4n,6n,5n],[x,y]=[2n,1n];while(e){if(e&1n)[x,y]=[(a*x+b*y)%m,(c*x+d*y)%m];e>>=1n;[a,b,c,d]=[(a*a+b*c)%m,(a*b+b*d)%m,(c*a+d*c)%m,(c*b+d*d)%m];}return [x,y];}
function rev(j,w){let s=[3n**BigInt(j),-BigInt([0,7,10][j])*(1n<<BigInt(j)),1n<<BigInt(j)],A=[s];for(const c of w){let [m,b,d]=s;s=c==="0"?[2n*m,2n*b,d]:[2n*m,2n*b-d,3n*d];A.push(s);}return A;}
const n=[1n,-5n,1n],A=rev(1,w1),B=rev(2,w2),both=[n,...A,...B],abs=x=>x<0n?-x:x;
function cmp([a,b,d],[p,q,r]){return [a*r-p*d,b*r-q*d];}
const [a1,b1,q1]=A.at(-1),[a2,b2,q2]=B.at(-1);
const c1=(b1-7n*q1)/3n,d1=q1/3n,c2=(b2-10n*q2)/9n,d2=q2/9n;
if(a1/3n+q1/2n!==F||a2/9n+q2/4n!==F)throw Error("F");
if(d1!==6n*3n**19n||d2!==4n*3n**19n||c1-c2!==20n*3n**19n)throw Error("Pell");
const [x,y]=pow(E,P*F); if((d1*x*x-c1)%F)throw Error("F-integrality");if(md((d1*x*x-c1)/F,P)!==2n**27n)throw Error("dyadic");
for(let i=0;i<both.length;i++)for(let j=0;j<i;j++){const [p,q]=cmp(both[i],both[j]);if(p===0n?q===0n:abs(p)*Lo<=abs(q))throw Error("collision "+i+","+j);}
for(const X of [A,B]){const [p,q]=cmp(X.at(-1),n);if(p>=0n||p*Lo+q>=0n)throw Error("size");for(const [p,c,d] of X)if(p*Lo+c<=0n||d<=0n)throw Error("positivity");}
if((F*2944409909n+c1)%3n**20n!==0n||(F*2944409909n+c2)%3n**19n!==0n)throw Error("ternary");

```
