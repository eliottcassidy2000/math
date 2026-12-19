# The cap-ten prime frontier forces a 19-billion separation between starts

The [46-gap cap-ten frontier](https://github.com/eliottcassidy2000/math/blob/9e29d8072660511c16786f7b3f3d72d8f59e4ff2/research/nemenyi-gilbreath-cap-ten-frontier-four-admissible-words.md) has two forward oriented tapes A and B, distinguished only by offset 78 versus 82, plus their reversals. They have the same third-row readout. Their **actual-prime endpoints cannot cluster**: any two distinct occurrences of these tapes among primes starting above 89 are at least **19,409,079,690** integers apart at their starting primes. No existence of even one occurrence is claimed.

## Exact ordered-pair separations

Each tape occupies p−1 of the residues at *every* prime p≤23. There is therefore just one possible start residue modulo M=223,092,870. It is 148,333,291 for either forward tape and 74,759,287 for either reversal. This already prohibits overlap, since every positive difference in any of the allowed difference classes is larger than 292. The smallest pair separation admitted by prime congruences is:

| earlier/later | A | B | reverse A | reverse B |
| --- | ---: | ---: | ---: | ---: |
| A | 19,409,079,690 | 19,409,079,690 | 65,515,729,776 | 65,515,729,776 |
| B | 51,757,545,840 | 112,661,899,350 | 65,515,729,776 | 65,515,729,776 |
| reverse A | 115,635,680,664 | 115,635,680,664 | 19,409,079,690 | 51,757,545,840 |
| reverse B | 115,635,680,664 | 135,044,760,354 | 19,409,079,690 | 112,661,899,350 |

The calculation simply walks the allowed difference progression and rejects the first full wheel of the **union**. Only primes at most 94 need checking, since there are 94 marked sites. In particular the oriented A→B and B→A minima differ by nearly a factor of three, though the isolated tapes share their first nine wheel constraints and the complete third row. As an unconditional counting consequence, above 89 there are at most 1+floor(X/19,409,079,690) distinct starts up to X for all four tapes combined. In the already-established cap-ten frontier regime this bounds the occurrence of the specific width-46 interior hot apex, not the prime-2 Gilbreath wall.

## Three equal-spaced copies

The first congruence-admissible common step for three copies of A is **74,207,381,348,100**; for three copies of B it is **69,795,050,565,240**. The progression step must be divisible by M, and for each prime up to 141 we check A, A+h, A+2h (or B) on a single wheel. Every larger prime has more residues than marked sites. This reverses the relative ordering of the same-type pair minima.

The minima for both pairs and triplets are sharp for congruence admissibility. For disjoint spans one may also make every unwanted point **inside those spans** composite by assigning it a distinct guarding prime larger than the entire union's span. Choose missing residues at small primes and the assigned guarding residues by CRT. The marked linear forms on the resulting progression are admissible (any prime outside the CRT modulus and below the number of forms was already accounted for; above that number cannot be covered). Dickson's conjecture would then give simultaneous *consecutive* occurrences inside each span; neither it nor any numerical search is invoked for the unconditional separation. Compared with [the smaller jointly placed prime windows](./gilbreath-modular-alias-hulls-exact-singular-series-and-extra-site-ranking.md), the new rigidity comes from nine forced local positions before any offsets are allowed to interact.

## Exact JavaScript replay
```js
function replay(){
const A=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],B=A.map(x=>x===78?82:x), R=a=>a.map(x=>292-x).reverse(), C=[A,B,R(A),R(B)];
const primes=n=>Array.from({length:n-1},(_,j)=>j+2).filter(p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;});
const M=223092870,P=primes(94),Q=primes(141), exp=[19409079690,19409079690,65515729776,65515729776,51757545840,112661899350,65515729776,65515729776,115635680664,115635680664,19409079690,51757545840,115635680664,135044760354,19409079690,112661899350];
const m=a=>{let r=0,N=1;for(const p of primes(23)){
 const S=new Set(a.map(x=>x%p));if(S.size!==p-1)throw Error("single residue");
 while(S.has((r%p+p)%p===0?0:p-r%p))r+=N;
 N*=p;
 }if(N!==M)throw Error("wheel");return r;};
const C0=C.map(m);
const ok=(a,b,p,h)=>new Set([...a.map(x=>x%p),...b.map(x=>(x+h)%p)]).size<p;
let answers=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++){
 const r=(C0[j]-C0[i]+M)%M;let h=r||M;
 for(;!P.every(p=>ok(C[i],C[j],p,h));h+=M){}
 if(h!==exp[4*i+j])throw Error("pair");
 answers.push(h);
}
const eq=[];
for(const a of [A,B]){
 const K=Q.map(p=>{const S=[...new Set(a.map(x=>x%p))];return new Set(Array.from({length:p},(_,h)=>h).filter(h=>new Set(S.flatMap(x=>[x,(x+h)%p,(x+2*h)%p])).size<p));});
 let k=1;while(!K.every((s,j)=>s.has(k*M%Q[j])))k++;
 eq.push(k*M);
}
if(String(C0)!=="148333291,148333291,74759287,74759287"||String(eq)!=="74207381348100,69795050565240")throw Error("anchors or triples");
return {C0,answers,eq};}
console.log(replay());
```
