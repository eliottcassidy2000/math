# Three arbitrary reflected defects: exact Pascal spectrum with agreeing endpoints

The [two-defect spectrum](https://github.com/eliottcassidy2000/math/blob/ce7d6c3ee0b33874fc3dddbf72a4234958bcb7fb/research/gilbreath-reflected-pascal-two-defects-fixed-endpoint-spectrum.md) and [affine four-defect spectrum](https://github.com/eliottcassidy2000/math/blob/64887e7e4c174896e1c3e6c5d764581f2afa6022/research/heraclitus-gilbreath-four-affine-mirror-pairs-sharp-report-maxima.md) leave room for a finite problem between them: three arbitrary mirror pairs, not an affine-flat assumption. At width 256 the exact endpoint-agreeing interval's extremes are **38 and 192** (52 different weights occur; not every integer in the interval occurs). There are 560 minimizing supports and 28 maximizing supports. Without the endpoint restriction the max is 233, attained by 280 supports; the minimum is unchanged.

## An exact enumerator

Choose one representative word of length m from each of d faulty pairs; let c_a count coordinates whose d-bit address type is a. For a nonempty subset I of the d representatives and an orientation assignment u⊆I, the number of report addresses containing all oriented required sets is 2^z, where z=Σ_(a&I=u) c_a (interchanging all orientation labels changes nothing). Away from the full report address, for each faulty pair at most one orientation can be contained. The full address is counted 2^|I| times, and actually contributes zero because the two mirror marks cancel. Thus the size of the simultaneous report intersection for I is
```
J_I = Σ_(u⊆I) 2^(Σ_(a&I=u) c_a) − 2^|I|.
```
The number of odd reports is
```
W = Σ_(I nonempty) (−2)^(|I|−1) J_I .
```
This is parity inclusion–exclusion, valid for any fixed d, not a pairwise union approximation. For d=3 it uses eight bins, weight each profile by its multinomial coordinate count, and divide by 2³·3! for the freely acting changes of representatives and order. Distinct allowed pairs are the row constraints that no two representative words equal or complement each other. Agreeing endpoints additionally exclude each all-zero or all-one representative.

At m=8 the endpoint restriction leaves 4,803 valid profiles, which account for all 333,375 allowed three-pair supports. One maximal support is the three mirror classes represented by 1,2,3, corresponding to three occupied types of multiplicities 1,1,m−2. This construction attains 3·2^(m−2) for all m≥3. A small-weight construction uses types 011,100,101,110 with counts a,b,1,1, a+b=m−2 and a,b≥1. Substitution gives 3·2^a+2·2^b−2. Taking a=⌊(m−2)/2⌋ gives 38 at m=8. Both constructions match the certified finite extremes through m=12 (with m=3 handled by direct census); global optimality is not asserted. Exact independent subset-transform comparisons passed for all 4,986 endpoint-agreeing supports through width 64.

The formula distinguishes [pairwise overlap from higher registered information](https://github.com/eliottcassidy2000/math/blob/7d99825ad774fed886b1a72c696158c46971b2a7/research/hardy-twin-chowla-fixed-cut-four-mobius-dispersion.md): here the triple intersection is exactly computable and genuinely appears with coefficient four. That is an analogy in observations, not transfer of a Chowla estimate. The mirror spectrum applies only to binary strips, not to the prime wall.

## Executable census

```js
function report(c,d=3){let W=0;for(let I=1;I<(1<<d);I++){let t=0,r=0;for(let h=I;h;h&=h-1)r++;for(let u=I;;u=(u-1)&I){let z=0;for(let a=0;a<c.length;a++)if((a&I)===u)z+=c[a];t+=2**z;if(!u)break;}W+=(-2)**(r-1)*(t-2**r);}return W;}
function census(m,d=3,cap=true){const c=Array(1<<d).fill(0),f=[1n];for(let i=1;i<=m;i++)f.push(BigInt(i)*f.at(-1));let min=1e9,max=-1,mn=0n,mx=0n,mp,xp,N=0n,profiles=0;const hist={};function rec(a,n){if(a+1<c.length){for(let x=0;x<=n;x++){c[a]=x;rec(a+1,n-x);}return;}c[a]=n;const types=c.map((x,i)=>x?i:-1).filter(x=>x>=0);function mixed(x){let p=0;for(const t of types){const v=t&x;p|=v?1<<((v&(v-1))?0:1):1;}return p==3;}for(let i=0;i<d;i++){if(cap&&!mixed(1<<i))return;for(let j=0;j<i;j++){let a=0,b=0;for(const p of types){if((p>>i&1)===(p>>j&1))a++;else b++;}if(!a||!b)return;}}
const w=report(c,d);let z=f[m];for(const i of c)z/=f[i]; // sequential divisions are exact
N+=z;hist[w]=(hist[w]??0n)+z;profiles++;
if(w<min){min=w;mn=0n;mp=[...c];}if(w===min)mn+=z;if(w>max){max=w;mx=0n;xp=[...c];}if(w===max)mx+=z;
}rec(0,m);let sym=2n**BigInt(d)*f[d];return {m,cap,min,max,mn:String(mn/sym),mx:String(mx/sym),N:String(N/sym),mp,xp,profiles,hist:Object.fromEntries(Object.entries(hist).map(([k,v])=>[k,String(v/sym)]))};}
for(let m=3;m<=12;m++)console.log(census(m));
console.log(census(8,3,false));
```
