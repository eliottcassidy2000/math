# Seven prime bits, two Frobenius sectors, one Hamilton-count clock

## Exact prime bits, with an explicit boundary

For consecutive odd primes let b[j]=((p[j]-1)/2) mod 2. An absolute difference reduces to XOR, so applying t adjacent absolute differences to the integer tape (p[j]-1)/2 and reducing modulo 2 gives (1+S)^t b, where (Sb)[j]=b[j+1]. Applying t centered Rule 90 ticks gives the same field at the centered spatial position: R=S+S^(-1)=S^(-1)(1+S)^2. Thus t centered ticks represent **2t** adjacent differences followed by recentering. In a window this equality is valid on the whole light cone only before it crosses the boundary. Wrapping seven sites makes a new periodic model, not a period of consecutive primes. A switched edge ij has bit b[i]+b[j], the XOR of actual half-gap parities between i and j whenever i<j in the original window. This is a cut encoding, not arbitrary tournament edge data. It forgets gap heights.

## All 64 switch masks

Let T be the Paley circulant with forward steps 1,2,4 on Z/7, or the carousel with steps 1,2,3. Reverse exactly the edges crossing the cut b. Complementing b changes no edge; choose its unique even-weight representative x. Rule 90 maps both representatives to the same word. Identify x with a polynomial in F2[z]/(z^7-1), choosing the cyclic generator with the same sign as this identification. The even-weight subspace is the kernel of evaluation at 1. For a primitive seventh root a in F8 the remaining spectrum splits as
```
x ↦ (u,v)=(x(a),x(a^-1)) ∈ F8 × F8.
S: (u,v) ↦ (a u,a^-1 v).
R: (u,v) ↦ (λ u,λ v), λ=a+a^-1.
```
Indeed the Frobenius orbits of a and a^-1 have exponents {1,2,4} and {6,5,3}. Also λ is neither 0 nor 1: the latter would give a order 3. Thus λ generates F8×. The zero mask is fixed. Each of the two axes without zero is one seven-element rotation orbit and R acts there as relabeling. In the mixed sector the product uv classifies rotation orbits (pick u arbitrarily and then v is forced). R multiplies the product by λ². So the remaining 49 masks form a single seven-tick clock **modulo** rotation, with seven masks per phase. This accounts for 1+7+7+49 without enumerating configurations.

## Hamilton readout

Enumerate Hamilton paths by the recursion F(i,M)=sum F(j,M∪{j}) over unused outneighbors, with F(i,V)=1, then sum over starts. In chronological order of the mixed clock starting at the cut mask 3, decimal masks use bits indexed 0 through 6 and show the least rotated representative:
    
| Mask | 3 | 15 | 27 | 63 | 5 | 9 | 43 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Paley | 87 | 69 | 69 | 135 | 87 | 87 | 69 |
| Carousel | 33 | 1 | 123 | 105 | 51 | 151 | 137 |

Masks 23 and 29 represent the two fixed axes (Paley 45, carousel 47); mask zero gives Paley 189 and carousel 175. Reflection j↦−j swaps the axes and maps either starting circulant to its converse, which has the same number of Hamilton paths by path reversal. No number of Hamilton-count reads from these two clocks distinguishes the axes. Within the mixed sector the Paley count needs exactly three consecutive ticks to identify the phase: two coincide at starts 3 and 9; all seven triples are distinct. One carousel read does it. All rotation classes occur in actual seven-consecutive-odd-prime windows by 463 as a starting prime. The sample shows all phases can be seeded; the subsequent wrapped evolution is algebraic.

Among these Paley and carousel clocks, 7 divides the count only at zero or mask 63 on the mixed clock. Their quotients are respectively 27 and 25 at zero; mask 63 gives 15 for carousel only. Hence no odd prime quotient occurs in this family. This is a restricted obstruction for the [Hamilton-count question of Chan and Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17), not a restriction on arbitrary tournaments.

## A compatible infinite comparison, not an absolute shtuka

For N=7^k run the same centered automaton on F2[Z/N]. Push a row down by XOR of coefficients over each fiber of Z/7^(k+1)→Z/7^k. This ring map intertwines spatial shift, Rule 90 and the index-doubling Frobenius σ:f(z)↦f(z²). Algebraically σR=R²σ, since (z+z^(-1))²=z²+z^(-2), and σ is invertible at every level. The augmentation-zero component at every level also has invertible R: the polynomial z+z^(-1) vanishes at a 7^k-th root only if z=1, and z^(7^k)-1 is squarefree. These statements pass to the compact inverse limit of the finite rows; neither an actual prime word in that inverse limit nor an arithmetic-geometric shtuka is supplied. In particular this compatibility is for XOR folding, not for the nonlinear absolute heights or the Hamilton count. The next test is whether any *positive-height* statistic, and not merely binary data, survives a compatible fold.

Mechanisms used: [Pascal rail decimation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-pulse-odd-lane-decimation.md), [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md), and [keep the marked Frobenius map before taking scalar observations](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md).

## Replay (JavaScript)

```js
console.log((() => {
const rot=x=>((x<<1)|(x>>6))&127, rinv=x=>((x>>1)|(x<<6))&127, R=x=>rot(x)^rinv(x);
const wt=x=>x===0?0:1+wt(x&(x-1));
function hp(x,steps){
 const a=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>i!==j&& Number(steps.includes((j-i+7)%7))!==(((x>>i)^(x>>j))&1)));
 function f(i,m){if(m===127)return 1;let t=0;for(let j=0;j<7;j++)if(!(m>>j&1)&&a[i][j])t+=f(j,m|1<<j);return t;}
 return a.reduce((v,_,i)=>v+f(i,1<<i),0);
}
const reps=[],repc=x=>{let a=x;for(let j=0;j<6;j++){x=rot(x);a=Math.min(a,x)}return a};
for(let x=0;x<128;x++)if(wt(x)%2===0&&repc(x)===x)reps.push(x);
const out=[],seen=new Set;
for(const x of reps){if(seen.has(x))continue;let y=x,a=[];do{seen.add(y);a.push([y,wt(y),hp(y,[1,2,4]),hp(y,[1,2,3])]);y=repc(R(y));}while(y!==x);out.push(a);}
const p=[];for(let n=3;p.length<1024;n+=2){let ok=true;for(let d=3;d*d<=n;d+=2)if(n%d===0){ok=false;break}if(ok)p.push(n)}
const X=i=>{let x=0;for(let j=0;j<7;j++)x|=((p[i+j]-1)/2%2)<<j;return x^(wt(x)%2?127:0);};
const first={};for(let i=0;i<=p.length-7;i++){const k=repc(X(i));if(!(k in first))first[k]=p[i];}
return {out,first,counts:[...new Set(reps.map(x=>hp(x,[1,2,4])))],p1024:p.at(-1)};
})());
```
