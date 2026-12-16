# Exact prime-bucket fault reserves for a pinned cap-109 Gilbreath cover

Take the [sharp shift-15, nine-gap class](https://github.com/eliottcassidy2000/math/blob/53ca0cd1391ee58ac6487dc68dc09a1871841d2f/research/gilbreath-shift-fifteen-nine-gap-sharp-109-fractional-89.md) and keep all its residues at primes through 109. Add higher prime buckets, each with one CRT residue, still avoiding all ten marked endpoints. A bucket fault **erases** a named divisibility certificate (it does not change the actual arithmetic). Require that the full interior remains certified after any r erasures of prime buckets, including new ones. Parity stays pinned; the model protects the odd-prime bucket layer.

The ten even-offset marks, in half-offset units, are 0,15,32,54,77,92,125,140,155,170. Among the 161 unmarked half-offsets, 115 have exactly one assigned prime in the original class; the counts at multiplicity 2,3,4,5,6 are 30,12,3,0,1. Swapping the final 107 and 109 assignments (respectively 74 and 71 in the source class) preserves the entire multiplicity profile. The formula below applies to either pinned class, not to a global optimization over all cap-109 classes. It uses [Parmenides’ prime-labelled pairing idea](https://github.com/eliottcassidy2000/abstract-structures/blob/b448efab8be57e968a8cef516d957b4822a9ed01/abstract-concepts/gilbreath-nine-gap-rainbow-completion-and-new-sharp-classes.md) on a different carrier: backup coverage of the full interior, with multiplicities.

| Erasures tolerated | Exact number of extra primes | Least possible largest new prime |
|---:|---:|---:|
| 1 | 105 | 757 |
| 2 | 250 | 1801 |
| 3 | 407 | 3041 |
| 4 | 567 | 4363 |
| 5 | 727 | 5743 |

For general r≥1 write c(x) for the original multiplicity at x. Then the exact number is
```
sum_(unmarked x) max(0,r+1−c(x)) − 10.
```
For r≥5 this is 161r−78. The corresponding exact cap is the prime of that index among the primes strictly larger than 109.

**Lower bound.** Each x independently needs r+1 distinct supplying primes; a smaller set can all be erased. Thus the multiplicity deficit is precisely the sum in the formula. At primes >109, no residue can hit three sites in this span, and only the ten primes 113 through 167 could hit two. So each new prime carries at most one unit of the deficit, except for those ten one-unit savings.

**Attainment with the first primes.** The ten labeled pairs in the replay form a matching on 20 of the 115 sites which are covered only once by the original class. Each pair uses its own prime (its half-offset difference), and none of those residues touches a marked endpoint. Put each remaining unit of deficit on a separate next prime >170. At those primes a single site is legal because the entire span is shorter than the prime. This uses exactly the first required number of new primes, proving the cap too. Chinese remaindering gives a single progression for the entire robust bank, whose sufficiently large members clear the interiors even with the prescribed number of missing certificates. Endpoint primality is not forced. This is a scoped certificate result, not a ten-prime witness or a statement about actual faults of primes.

```js
const E=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,i)=>i+1).filter(x=>!E.includes(x));
const base=[[3,1],[5,3],[7,3],[11,6],[13,5],[17,5],[19,4],[23,12],[29,2],[31,7],[37,21],[41,29],[43,36],[47,26],[53,20],[59,27],[61,41],[67,47],[71,4],[73,11],[79,65],[83,51],[89,30],[97,62],[101,9],[103,14],[107,74],[109,71]];
const swap=base.map(([p,r])=>[p,p===107?71:p===109?74:r]);
const pairs=[[113,6,119],[127,8,135],[131,11,142],[137,14,151],[139,20,159],[149,12,161],[151,16,167],[157,9,166],[163,2,165],[167,1,168]];
const isPrime=p=>{if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;};
const count=(B,x)=>B.filter(([p,r])=>x%p===r).length;
const legal=([p,r])=>isPrime(p)&&E.every(x=>x%p!==r);
if(!base.every(legal)||!swap.every(legal)||X.some(x=>count(base,x)!==count(swap,x)))throw Error("swap");
const hist={};for(const x of X){const z=count(base,x);hist[z]=(hist[z]??0)+1;}
if(JSON.stringify(hist)!=='{"1":115,"2":30,"3":12,"4":3,"6":1}')throw Error("multiplicities");
const P=Array.from({length:6000},(_,i)=>110+i).filter(isPrime);
if(P.filter(p=>p<170).join()!==pairs.map(z=>z[0]).join()||new Set(pairs.flatMap(z=>z.slice(1))).size!==20)throw Error("matching");
for(const [p,x,y] of pairs)if(y-x!==p||!legal([p,x])||count(base,x)!==1||count(base,y)!==1)throw Error("matching labels");
for(const [faults,extra,cap] of [[1,105,757],[2,250,1801],[3,407,3041],[4,567,4363],[5,727,5743]]){
 let B=pairs.map(([p,x])=>[p,x]);
 for(const x of X)for(let i=count(base,x)+count(B,x);i<faults+1;i++)B.push([P[B.length],x]);
 if(B.length!==extra||B.at(-1)[0]!==cap||new Set(B.map(z=>z[0])).size!==extra||
    !B.every(legal)||X.some(x=>count(base,x)+count(B,x)<faults+1))throw Error("reserve");
}
```
