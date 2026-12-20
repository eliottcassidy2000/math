# Exact guard cutoffs for six actual Gilbreath record tapes

A **shape guard** chooses one residue at each selected odd prime, with no marked offset in that residue, covering every skipped offset. It gives a progression on which any simultaneous marked-prime hit is automatically consecutive. The sharp shape guard cutoff need not be the factor cutoff at an actual consecutive-prime hit.

Applying the [cap-eleven adjacency question](https://github.com/eliottcassidy2000/abstract-structures/blob/ff7a9f6072ca35db2a542006ebb4ec8cf445dbbc/abstract-concepts/gilbreath-cap-eleven-small-prime-adjacency-guard.md) to the sharp shorter tapes gives the following exact separation. The last column is the offset where the actual hit requires its largest least prime factor.

| Half-gap word | Actual start | Sharp shape guard | Actual guard | Binding offset |
|:---|---:|---:|---:|---:|
| 45154515673 | 456792191 | 31 | 10663 | +66 |
| 64272427246 | 4771759919 | 29 | 2687 | +84 |
| 765154515673 | 591027781433 | 37 | 334177 | +6 |
| 373215181518 | 1311466727 | 29 | 4093 | +54 |
| 345154515 | 5658477233 | 23 | 17839 | +50 |
| 515451545 | 4034348767 | 23 | 53629 | +16 |

In particular the two cap-seven eight-runs have **the same span 92 and the same length**, yet their sharp small-prime cutoffs differ, 31 versus 29. Euler and Parmenides's newer cap-seven nine-run has shape cutoff 37, but its actual offset +6 requires 334177. The earlier cap-eight nine-run has sharp shape cutoff 29, even though both nine-runs are nine threes in the same difference row. Run length, span, and the unmarked row are therefore insufficient readouts.

## Certificate and completeness

At cutoff P, remove the holes already covered by primes with exactly one allowed phase. Each remaining hole must have a covering residue at one unused prime. Branch on a hole with the fewest candidates and try all its compatible prime–phase assignments. Removing the newly covered holes and fixing that prime leaves an exact smaller cover problem, so failure exhausts all assignments. The preceding prime fails in every row and an explicit guard succeeds at the stated prime. No optimization over the actual start is concealed in the last column: exact trial division gives the least factor of each skipped site and independently confirms all marked primes.

The [mixed Pascal seam](https://github.com/eliottcassidy2000/math/blob/5b99766fc40575aff75e4738d2381b06cdc25d47/research/gilbreath-mixed-pascal-seam-near-primorial-scale.md) motivates keeping named residues; the [Schläfli mixed links](https://github.com/eliottcassidy2000/math/blob/b22348a81224148955dcaf12e535776fbb1dbbd2/research/erdos600-order62-size30-all-pages-closed.md) motivate testing joint coverage rather than counting per-prime capacities; the [toothpick contact code](https://github.com/eliottcassidy2000/math/blob/85d1d3c9d759dd8044c7e1584ff7252b8d88a094/research/tournament-two-arc-selector-toothpick-contact-code.md) motivates retaining which single contact binds. The numerical conclusions concern these six templates and six actual starts, not a uniform prime gap or unrestricted Gilbreath estimate.

```js
function guardChoice(w,Q){
const z=[0];for(let a of w)z.push(z.at(-1)+2*+a);const H=Array.from({length:z.at(-1)/2-1},(_,j)=>2*j+2).filter(x=>!z.includes(x));
const P=[];for(let p=3;p<=Q;p+=2)if(P.every(q=>p%q))P.push(p);const phases=P.map(p=>Array.from({length:p},(_,a)=>a).filter(a=>z.every(x=>x%p!==a)));
if(phases.some(v=>!v.length))return {found:false,empty:true};
const unit=phases.map((x,i)=>x.length===1?[P[i],x[0]]:null).filter(Boolean);
const R=H.filter(x=>unit.every(([p,a])=>x%p!==a)),U=(1n<<BigInt(R.length))-1n;
const masks=phases.map((A,i)=>A.map(a=>[a,R.reduce((s,x,k)=>x%P[i]===a?s|(1n<<BigInt(k)):s,0n)]).filter(x=>x[1]));let checks=0,ans;
function go(remaining,used,bank){
 checks++;if(!remaining){ans=bank;return true;}
 let eligible=null;for(let k=0;k<R.length;k++)if(remaining&(1n<<BigInt(k))){
  const C=[];for(let i=0;i<P.length;i++)if(!(used&(1n<<BigInt(i))))for(let j=0;j<masks[i].length;j++)if(masks[i][j][1]&(1n<<BigInt(k)))C.push([i,j]);
  if(!C.length)return false;if(eligible===null||C.length<eligible.length)eligible=C;
 }
 eligible.sort(([i,j],[k,l])=>masks[i][j][1]>masks[k][l][1]?-1:1);
 for(let [i,j] of eligible){const [a,b]=masks[i][j];if(go(remaining&~b,used|(1n<<BigInt(i)),bank.concat([[P[i],a]])))return true;}
 return false;
}
const found=go(U,0n,unit);return {found,checks,ans,R:R.length,holes:H.length,z};
}
const A=[["45154515673",456792191,29,31,10663,66],["64272427246",4771759919,23,29,2687,84],["765154515673",591027781433,31,37,334177,6],["373215181518",1311466727,23,29,4093,54],["345154515",5658477233,19,23,17839,50],["515451545",4034348767,19,23,53629,16]];
function least(n){for(let d=3;d*d<=n;d+=2)if(n%d===0)return d;return 0;}
for(let [w,n,p,q,m,j] of A){
 const L=guardChoice(w,p),U=guardChoice(w,q);if(L.found||!U.found)throw Error("cutoff");
 const z=U.z,H=Array.from({length:z.at(-1)/2-1},(_,i)=>2*i+2).filter(a=>!z.includes(a));
 if(U.ans.some(([p,r])=>z.some(x=>x%p===r))||H.some(x=>!U.ans.some(([p,r])=>x%p===r)))throw Error("guard");
 const F=H.map(a=>[a,least(n+a)]);
 if(z.some(a=>least(n+a))||F.some(x=>!x[1])||Math.max(...F.map(x=>x[1]))!==m||JSON.stringify(F.filter(x=>x[1]===m))!==JSON.stringify([[j,m]]))throw Error("actual");
 console.log(w,q,U.ans);
}
```

## All 18 cap-seven eight-run shapes

The same replay, applied to every distinct cap-seven word of length eight in [Shannon's complete catalog](https://github.com/eliottcassidy2000/math/blob/5ed8c788400fc4a375abce63e669a713aa6daec0/research/shannon-gilbreath-cap-seven-sharp-eight-hundred-billion.md), gives counts **5, 5, 8** at cutoffs 23, 29, 31 respectively. Reversal preserves the cutoff because reflection permutes all allowable residue classes and preserves incidence. The eighteen words have 4 self-reversing words, namely 24272427242, 51545154515, 64272427246, 76515451567. The computed pairs below give the preceding failing prime and the first successful prime. Each pair can be run directly using guardChoice.

```js
const eight=[["15123732373",23,29],["15451545156",23,29],["24272427242",19,23],["24272427246",19,23],["37323732151",23,29],["37651545154",29,31],["37651545156",29,31],["42724272427",19,23],["45154515673",29,31],["51545154515",29,31],["54515451567",29,31],["64272427242",19,23],["64272427246",23,29],["65154515451",23,29],["65154515673",29,31],["72427242724",19,23],["76515451545",29,31],["76515451567",29,31]];
for(const [word,p,q] of eight)if(guardChoice(word,p).found||!guardChoice(word,q).found)throw Error(word);
```
