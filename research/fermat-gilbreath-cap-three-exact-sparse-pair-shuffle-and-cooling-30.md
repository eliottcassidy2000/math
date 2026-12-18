# Cap-three sparse-defect shuffles: exact conditional cooling law for the million-gap prime tape

This follows the [cap-two handoff replay](https://github.com/eliottcassidy2000/math/blob/09c7a33f910fa21e00d4c6af5535c2b9f2faf5c3/research/riemann-gilbreath-cap-two-handoff-by-extreme-run-pascal-transform.md) and the [fixed-parity cap-two benchmark](https://github.com/eliottcassidy2000/math/blob/7ca3f5496df16b58c823b4bd319af8c80cdc7a3b/research/hardy-gilbreath-cap-two-fixed-parity-handoff-distribution.md). Instead of drawing a generic cap-three row, we keep the entire actual depth-140 prime-gap parity tape and its sparse defect counts. The ensuing shuffle is synthetic. It quantifies exactly what the named locations of the four surviving defects contribute.

## Actual row: independently replayed

Take 1,048,576 consecutive half-gaps starting at prime 3, through prime 16,290,089. Apply adjacent absolute differences. First cap three occurs at depth 140, length 1,048,436, with counts

|Height|Count|
|---:|---:|
|0|524142|
|1|524290|
|2|2|
|3|2|

The two 2s occur at zero-based indices 733574 and 733586; the two 3s at 733578 and 733582. All four lie in a single span-12 strip, at equal spacing four. In particular the seven-cell extreme strip 3,0,0,0,3,0,0 ends after four more folds. The 3 counts over depths 140..144 are 2,3,3,4,0, and 144 is the global cap-two handoff. These are actual computations, not random samples.

## An exact pair formula

For any fixed binary parity tape with a odd sites and b even sites, put two 3s uniformly at distinct odd sites and two 2s uniformly at distinct even sites; all remaining entries equal their parity. This retains the *whole parity tape* and all four height counts, not just the number of odd places.

First omit the two 2s. For an odd site j let L_j be the number of consecutive zero-parity positions immediately on its left plus those on its right, and let f_j be the survival time to extinction of a single 3 when all other odd entries are 1. It is exactly the number of binary adjacent-XOR folds until the segment extending between its neighboring odd sites becomes all zero or empty, starting with a single one at j in that segment. The cap-three extreme-window lemma proves this: an apex of 3 needs an entirely extreme window with odd Pascal sum; the interior odd entries are barriers.

For two chosen odd sites that are not consecutive in the ordered odd-site list, the same barrier separates them and their extinction time is max(f_i,f_j). For a consecutive pair, instead use the one larger zero interval between the surrounding unchosen odd sites and place two ones at the named positions. Let g_j be the binary extinction time of that segment. This is an exact local triangle test; double-one Pascal cancellation is allowed.

Write N_t=#{j:f_j≤t}. The exact cumulative count for unordered odd pairs with cap-two time at most t is

    binom(N_t,2) +
    sum_{j consecutive pair} (1_{g_j≤t} − 1_{max(f_j,f_(j+1))≤t}).

It includes every one of the binom(a,2) pairs without enumerating them individually. It costs only the sum of the short local triangle costs across odd runs, plus sorting or histogramming; in particular bounded run lengths give linear time. The formula handles boundaries by truncating to the finite row.

## Adding back the two inner even marks: rigorous error bar

Turning a 0 into 2 cannot introduce a 3 at any fold: it can only remove entirely extreme windows from the fixed parity test. For a pair i,j, it can affect extinction only if a 2 lies in the union of the zero-parity neighborhoods specified above. For consecutive odd sites, count the shared intervening zero run just once. Let its size be T(i,j).

A union bound on the two uniform even picks shows that the full four-defect shuffled law and the exact two-odd-position law differ in total variation by at most 2 E[T]/b. In general

    E[T] = (2/a) sum_j L_j − (1/binom(a,2)) sum_{consecutive odd j} (j_next−j−1)
         ≤ 4b/a.

Thus error ≤8/a, even when the longest even run is large. This is a finite coupling bound and not an independence claim about the prime row. The two inner marks always move the cap-two time weakly earlier, so the displayed cumulative probabilities are also lower bounds for the full shuffle.

For the actual depth-140 parity tape a=524292, b=524144, the exact mean T is 3.9988670446254324, giving error at most 0.000015259. The two-odd-position law has binom(a,2)=137440788486 equally likely pairs and mean 3.75864652224 folds. Its CDF (rounded) is:

|Fold count t|Probability of cooling by t|
|---:|---:|
|1|0.0626465931|
|2|0.3173623755|
|3|0.4727037036|
|4|0.7728422912|
|5|0.8281142207|
|6|0.9010274654|
|10|0.9931909311|
|16|0.9999237065|
|20|0.9999771119|
|26|0.9999999999709|
|30|1|

The actual four-fold wait is ordinary under the marginal cooling distribution, even though the marked locations are extraordinarily clustered.

The sharp *worst possible* cooling wait with exactly the same parity and all four counts is **30 folds**, not four. With no even blockers there are exactly two pairs of odd addresses attaining it: (76951,76968) and (565149,565151). Their extreme spans have 30 and 33 sites respectively. Put the two 2s in any even positions outside the corresponding interval and the wait is exactly 30. Adding blockers cannot exceed this bound. A single 3 instead has maximum wait 26. These are sharp, finite statements about compatible synthetic rows, not actual alternative prime sequences.

## Exact clustering diagnostic

Under the full shuffle the four positions are chosen uniformly subject to two of each parity. There are precisely 1,048,822 odd-site pairs separated by at most 4, giving probability 7.63108253e−6. To count all four selected locations having span at most 12, let i be the leftmost and count O and E in the next twelve positions; add O binom(E,2) for odd i or E binom(O,2) for even i. The count is 86,448,098.

The total selection count is

    binom(524292,2) binom(524144,2) = 18879307107405742535856.

Hence a span-12-or-smaller cluster has probability 4.57898680e−15. The stricter event of an exact four-term progression with step four and parity even,odd,odd,even has 66,178 placements and probability 3.50531932e−18. These are descriptive post-hoc comparisons to a precisely specified shuffle model, **not** a calibrated statistical significance claim about primes. They show how much marked spatial dependence the parity-plus-count histogram discards. In particular the finite handoff is not explained by shuffling the defective heights independently, even though its timing alone would not reject that model.

## Exact replay outline

```js
let n=1048576,lim=16290110;
let composite=new Uint8Array(lim+1);
for(let p=2;p*p<=lim;p++)if(!composite[p])for(let i=p*p;i<=lim;i+=p)composite[i]=1;
let G=new Uint16Array(n),j=0,last=3;
for(let p=5;p<=lim&&j<n;p+=2)if(!composite[p]){G[j++]=(p-last)/2;last=p;}
if(j!==n||last!==16290089)throw Error("sieve");
let len=n;
for(let t=0;t<140;t++){for(let i=0;i<len-1;i++)G[i]=Math.abs(G[i+1]-G[i]);len--;}
let O=[],c=[0,0,0,0];
for(let i=0;i<len;i++){c[G[i]]++;if(G[i]%2)O.push(i);}
if(c.join()!=="524142,524290,2,2")throw Error("counts");
const a=O.length,b=len-a;const C2=x=>x*(x-1)/2;
function time(L,pos){let z=Array(L).fill(0);for(let j of pos)z[j]=1;
 let d=0;while(z.some(Boolean)){z=z.slice(1).map((x,i)=>x^z[i]);d++;}return d;}
let H=Array(40).fill(0),corr=Array(40).fill(0),f=[],sumL=0,sumG=0;
for(let j=0;j<a;j++){
 let x=O[j],l=j?O[j-1]+1:0,r=j+1<a?O[j+1]-1:len-1;
 let z=time(r-l+1,[x-l]);f.push(z);H[z]++;sumL+=r-l;
}
let out=[];
for(let j=0;j<a-1;j++){
 let x=O[j],y=O[j+1],l=j?O[j-1]+1:0,r=j+2<a?O[j+2]-1:len-1;
 let z=time(r-l+1,[x-l,y-l]);corr[z]++;corr[Math.max(f[j],f[j+1])]--;sumG+=y-x-1;
 if(z===30)out.push([x,y]);
}
if(JSON.stringify(out)!=="[[76951,76968],[565149,565151]]")throw Error("worst pair");
let cum=0,prev=0,total=0;
for(let d=0;d<40;d++){cum+=H[d];let pairs=C2(cum);total+=pairs-prev+corr[d];prev=pairs;
 if(d===4&&total!==106220653878)throw Error("CDF");}
if(total!==C2(a))throw Error("partition");
let count=0,ap=0;
for(let i=0;i<len;i++){let o=0,e=0;for(let j=i+1;j<=Math.min(len-1,i+12);j++)if(G[j]%2)o++;else e++;
 count+=G[i]%2?o*C2(e):e*C2(o);
 if(i+12<len&&G[i]%2===0&&G[i+4]%2&&G[i+8]%2&&G[i+12]%2===0)ap++;}
if(count!==86448098||ap!==66178)throw Error("cluster count");
```

## Archive routes

- [March pentagram angle versus pentagon angle](https://github.com/eliottcassidy2000/math/commit/72d8475ec04efb1bc8c24eea7388b2d9835ac3ff): 144° is the central step of {5/2}, not the regular pentagon interior angle 108°. Shared numeral with handoff depth 144, entirely different object. The archive's near-periodic leading-digit discussion is exploratory, not an exact repeating law.
- [DLO finite-cut shuffle closure](https://github.com/eliottcassidy2000/math/commit/ef663d49466200474f568e3d03922a3f53fae524) proves a two-cut cofinality obstruction. Its useful analogue is that a shuffle preserving coarse invariants may still alter how endpoints fit; our adjacent odd-pair correction retains that precise order information.
- [Rule 30 extreme-edge lifetimes](https://github.com/eliottcassidy2000/math/commit/298cd04dcb7433339c8d4f5d5e43fc9d51c3bbae) proves a Poisson law for true iid initial bits using separated spare labels and strip kills. The present finite exact shuffle coupling is different: no iid prime-gap assumption and no asymptotic Poisson law for actual primes.

**Open:** what arithmetic forces the real surviving high defects into such narrow clusters, and what would control their approach to the left wall on every prefix? The observed cap-two handoff certifies one finite prefix. The shuffle calculation does not prove Gilbreath.
