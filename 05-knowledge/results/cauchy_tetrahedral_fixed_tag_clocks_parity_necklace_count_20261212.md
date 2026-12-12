# Parity necklaces count the optimal clocks at fixed tetrahedral tags

For fixed primitive, full-core-injective tags, take a viable ordered stack orientation in [Shannon's fixed-tag criterion](https://github.com/eliottcassidy2000/math/commit/cd3b3b1d2c96987e203e3daf3aaac4e06be36269). Write d for the kernel's minimum nonzero layer displacement in that orientation. Shannon determines the least period; here we count **all optimal clocks of each least period**, modulo integer translation of the start set (not reversal).

The only possible least clock periods are 30m with m|d and d/m odd. For each such m the number of translation classes is
```
N(m) = (1/(2m)) Σ_{q|m, q odd} μ(q) 2^(m/q).
```
This is per chosen viable layer direction; different choices of ordered coordinates for the same direction are not added again. In Shannon's family forcing d=2^j, **all** clocks have the minimal period 30·2^j, and there are exactly 2^(2^j−1−j) translation classes. For j=1,2,3,4 the counts are 1,2,16,2048. Thus an unbounded minimum period can coexist with exponentially many different clocks *at that same period*.

## From kernel-invariant stacks to translation classes

In canonical coordinates use h=y−z=5i and f=x−2z≡s_i mod6. The seam bits ε_i are defined by s_(i+1)−s_i=2+3ε_i mod6. The kernel condition says the word is d-periodic with prescribed parity e of the number of ones in a d-block. When d is even this is odd parity; when d is odd it can be either parity from the fixed tags. If the least period is m|d, the parity over d sites equals (d/m) times the parity over m. Thus in the even case d/m must be odd; in the odd case it automatically is. In all allowed cases the primitive m-word has the same prescribed parity e.

Each such seam word describes a stack invariant under the tag kernel. Since the tag map is primitive, its image is the full integer line, and the pullback of the projected start set is exactly the stack (not merely a subset of the stack). A translation between projected patterns lifts to any integer vector over that translation. Since it must take a stack with layers h∈5Z to one with the same layers, it shifts the layer index by an integer, and at most adds a constant to all f-residues. It therefore rotates the seam word but does not alter its bits, reverse their order, or complement them. Conversely a rotation of the word, together with its change in the base f-residue, is realized by an integer translation of the stack, since (f,h,z) are unimodular coordinates. This proves the necklace correspondence. The same marked orientation and its reverse describe the same family in different coordinates, not a second count. Distinct unordered layer orientations in a fixed lattice frame give distinct families: the translated lifted stack still has its unique orientation from the local classification.

## Count words with exact period

When the prescribed parity is odd, any repetition count q that divides a candidate word length m must be odd. For each odd q|m there are exactly 2^(m/q−1) length-m words of odd parity formed by repeating a block q times. Möbius inversion gives the primitive-word count in the formula; division by m counts rotations since the words are primitive. If the parity is even in the permitted application, d and m are odd; complementing all bits is a bijection to the odd words and preserves least period. This proves the same formula in both cases.

As an equivalent labeled count, there are exactly 30·2^(d−1) distinct offset sets viewed modulo the common (not necessarily minimal) period 30d, for this fixed orientation. Each class of least period 30m gives 30m distinct shifted sets mod 30d. The seam words with the one parity condition number 2^(d−1) when counted with a fixed layer index, yielding the stated identity. The clock labels can be interpreted as a fixed translation register plus one parity-constrained binary word; this is not a classifier for unrestricted nonperiodic tetrahedral packings.

## Archive ledger and replay

- [March Witt and necklace correspondence](https://github.com/eliottcassidy2000/math/commit/56030c366ed557b628ca44438ad618a329b04992): sum by exact period, not number of marked starting positions, before Möbius inversion.
- [July signed Burnside and A000568](https://github.com/eliottcassidy2000/math/commit/a6ad57d06af24d42df89ef89c4659ca8135e596b): the parity constraint must survive the symmetry quotient; here translation is a rotation, not a reversal or complement.
- [October spectrum and growing-run entropy barriers](https://github.com/eliottcassidy2000/math/commit/5111e02a42f7a2265c14435913c09cd60347f508): a least period alone does not measure multiplicity. In the fixed family the period is forced while the number of admissible clocks grows exponentially.

The replay enumerates parity words, keeps primitive necklace representatives, projects each to an actual cyclic start set, checks that distinct necklaces give nontranslate start sets, and checks the 20-address supports do not overlap.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a),mod=(a,m)=>(a%m+m)%m;
const T=[];for(let x=0;x<=3;x++)for(let y=0;y+x<=3;y++)for(let z=0;z+x+y<=3;z++)T.push([x,y,z]);
function mu(n){let v=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;v=-v;if(n%p===0)return 0;}return n>1?-v:v;}
function calc(d){
 let b=11;while(b%3!==d%3||gcd(b,5*d)>1)b++;
 const a=5*d,c=58*a-b, e=mod(-b-2*d,6)/3, out=[];
 for(let m=1;m<=d;m++)if(d%m===0&&((d/m)&1)){
  const Q=30*m, clocks=new Set();let n=0;
  for(let w=0;w<(1<<m);w++){
   let ones=0;for(let j=0;j<m;j++)ones+=w>>j&1;if(ones%2!==e)continue;
   let canon=true;
   for(let j=1;j<m;j++)if(((w>>j)|((w&((1<<j)-1))<<(m-j)))<=w){canon=false;break;}
   if(!canon)continue;n++;
   const S=[];let f=0;for(let j=0;j<m;j++){S.push(mod(a*f+5*b*j,Q));f+=2+3*(w>>j&1);}
   const k=[...S.map(t=>S.map(x=>mod(x-t,Q)).sort((x,y)=>x-y).join(','))].sort()[0];
   if(clocks.has(k))throw Error("same translate class");clocks.add(k);
   const pack=new Set(S.flatMap(t=>T.map(([x,y,z])=>mod(t+a*x+b*y+c*z,Q))));
   if(pack.size!==20*m)throw Error("collision");
  }
  let expected=0;for(let k=1;k<=m;k+=2)if(m%k===0)expected+=mu(k)*2**(m/k);
  if(n!==expected/(2*m))throw Error("count");
  out.push([m,n]);
 }
 return [d,e,out];
}
console.log([2,4,5,7,8,10,11,14,16].map(calc));
```
