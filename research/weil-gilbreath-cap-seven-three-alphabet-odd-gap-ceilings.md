# Three odd half-gap alphabets at cap seven: exact wheel ceilings 7, 15, 64

Adding gap 14 to the earlier [raw odd-half-gap test](https://github.com/eliottcassidy2000/math/blob/74cdb80ae06e6e5808dc30c23c27c54aeabf28ee/research/littlewood-gilbreath-cap-five-odd-half-gap-run-sharp-wheel-28.md) makes the gap alphabet matter sharply. Use any displayed alphabet of three **full** gap sizes, and require a run of consecutive odd primes using only those sizes. Here are the unconditional upper bounds and the independent direct census through starts 50 million:

| Allowed gaps | Global upper bound | Admissible words attaining the bound | Shortest extremal span | Actual maximum through 50 million | Attaining start(s) |
|---|---:|---:|---:|---:|---|
| 2,6,14 | 7 | 1 | 38 | 7 | 344231, 9646271, 48691151 |
| 2,10,14 | 15 | 2 | 134 | 8 | 9653381 |
| 6,10,14 | 64 | 24 | 632 | 10 | 2105881, 38368973 |

The 7 bound is attained on actual primes. The 15 and 64 bounds are sharp for admissible offset words, but occurrence of their extremal tapes on actual consecutive primes is not proved. These bounds do not include the four-gap alphabet {2,6,10,14}.

## Exact modular proof

Grow the word from offset zero. For each prime up to 83 keep the *set* of residues occupied by the marked offsets, updating with the next full gap. Delete a branch the first time it fills one residue wheel. Thus all viable words are enumerated without taking an enormous product modulus, and there are no surviving words at lengths 8, 16 and 65, respectively. Any actual run with starting prime above 83 avoids every filled wheel, because a prime divisor in the tested set must be strictly smaller than each mark. For lower starts the direct sieve checks through the whole largest possible violating span (at most 65·14), and finds lower-run maxima 4, 2, 2 in table order. At an extremal word no untested prime can be an obstruction: fewer than 83 sites are marked. Hence the admissible counts are exact. As in the [earlier composite-guard argument](https://github.com/eliottcassidy2000/math/blob/74cdb80ae06e6e5808dc30c23c27c54aeabf28ee/research/littlewood-gilbreath-cap-five-odd-half-gap-run-sharp-wheel-28.md), every extremal word is conditionally realized under Dickson: assign one distinct large prime to every skipped odd site, use CRT, then apply the conjectural prime-tuples result to the marked sites.

For {2,6,14}, there is also a short proof. Modulo 3 the non-six gaps both have residue 2, so above 3 at most one of these steps can occur before a mark would be divisible by 3. Modulo 5 there can be at most three successive gap-six steps. Seven steps therefore need three sixes on each side of the exceptional step. A middle gap 14 fills the mod-five wheel, but a middle gap 2 survives. The actual examples certify that remaining tape.

This is a [named residue-tree census](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) on actual marked candidates rather than independent length estimates. It complements the [raw even alphabets](https://github.com/eliottcassidy2000/math/blob/1cdad4bc712f4b6d690636736670bb0241423f27/research/heraclitus-gilbreath-raw-even-half-gap-ceilings-five-eighteen.md) and the [binary defect law](https://github.com/eliottcassidy2000/math/blob/56d51830d00dac0be7a8194e1b639e579890194f/research/lagrange-gilbreath-dyadic-offset-parity-defect-law.md). A run of L odd half-gaps gives an even half-gap difference block of length L−j in row j≥1. The parity signature does not tell which alphabet produced it, and neither this wheel result nor the finite scan bounds arbitrary gaps or proves Gilbreath.

## Independent prime replay

The sieve includes every consecutive prime, not merely the tested marks. It extends 1000 past the start limit, more than any possible maximum run given the proved wheel ceilings.

```js
const R=(()=>{

function catalog(A){
 const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83], bit=[...P].map(()=>1n), full=P.map(p=>(1n<<BigInt(p))-1n);
 let counts=[],short=Infinity,sample;
 function rec(L,Z,M,t){
  counts[L]=(counts[L]||0)+1;
  if(L===counts.length-1&&L>0&&(!sample||sample.length<L||sample.length===L&&Z<short)){short=Z;sample=t.slice();}
  if(L>=80)throw Error("raise tested primes");
  for(const g of A){
   const y=Z+g,N=P.map((p,j)=>M[j]|(1n<<BigInt((2*y)%p)));
   if(N.every((m,i)=>m!==full[i])){t.push(g);rec(L+1,y,N,t);t.pop();}
  }
 }
 rec(0,0,bit,[]);
 if(sample?.length!==counts.length-1)throw Error("witness");
 return {A,counts,short:2*short,sample};
}
function actual(N,A){
 const b=N+1000, C=new Uint8Array(b+1); C[0]=C[1]=1;
 for(let p=2;p*p<=b;p++)if(!C[p])for(let v=p*p;v<=b;v+=p)C[v]=1;
 let prev=3,m=0,begin=3,best=0,end=0,hits=[],loBest=0;
 for(let q=5;q<=b;q+=2)if(!C[q]){
  if(A.includes((q-prev)/2)){if(!m)begin=prev;m++;if(begin<=N){if(m>best){best=m;hits=[];}if(m===best)hits.push([begin,q]);}if(begin<=83)loBest=Math.max(loBest,m);}
  else m=0;prev=q;
 }
 return {N,A,best,hits,loBest};
}
const T=[[1,5,7],[1,3,7],[3,5,7]];
return T.map(A=>[catalog(A),actual(50000000,A)]);
})();
const T=R.map(([a,b])=>[a.counts.length-1,a.counts.at(-1),a.short,b.best,b.loBest,b.hits.map(x=>x[0])]);
if(JSON.stringify(T)!==JSON.stringify([[15,2,134,8,2,[9653381]],[7,1,38,7,4,[344231,9646271,48691151]],[64,24,632,10,2,[2105881,38368973]]]))throw Error(JSON.stringify(T));
console.log(R);
```

## A span fence for the full four-gap alphabet

The three ceilings also constrain every long run that uses the full alphabet {2,6,10,14}, though they do not bound its length. Write L for the number of gaps, n_g for the count of gap g, and S for the full span. In every window of 8 gaps there is a 10; in every 16 there is a 6; in every 65 there is a 2; and in every 29 there is a 14 by [Littlewood's ceiling without 14](https://github.com/eliottcassidy2000/math/blob/74cdb80ae06e6e5808dc30c23c27c54aeabf28ee/research/littlewood-gilbreath-cap-five-odd-half-gap-run-sharp-wheel-28.md). Disjoint windows give the corresponding floor bounds on n_g.

If the run begins above 3, its non-six gaps alternate modulo 3: gaps 2 and 14 change residue from 2 to 1, and gap 10 from 1 to 2. Hence Δ=n_10−n_2−n_14 is −1, 0 or 1. Two equivalent exact ledgers are

    S = 6L + 12 n_14 + 4Δ
      = 12L − 12 n_2 − 6 n_6 − 2Δ.

Consequently every such run has the all-height **span** bounds

    6L + 12 floor(L/29) − 4 ≤ S
      ≤ 12L − 12 floor(L/65) − 6 floor(L/16) + 2.

This is a marked arithmetic constraint on a long run, not an all-height upper bound on L. In particular the asymptotic lower average gap in this fixed parity alphabet is at least 6+12/29. In the same exact scan through starts at 50 million, allowing all four gaps still gives a unique maximum of 14, starting 4201 and ending 4289. Its gaps are 10,6,2,10,2,10,2,10,6,2,10,2,10,6; here Δ=1 and the first span ledger is 88. This finite comparison does not exclude longer runs at greater heights.

Append this to the replay above to reproduce the complete four-gap scan:

```js
const full=(()=>{
function catalog(A){
 const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83], bit=[...P].map(()=>1n), full=P.map(p=>(1n<<BigInt(p))-1n);
 let counts=[],short=Infinity,sample;
 function rec(L,Z,M,t){
  counts[L]=(counts[L]||0)+1;
  if(L===counts.length-1&&L>0&&(!sample||sample.length<L||sample.length===L&&Z<short)){short=Z;sample=t.slice();}
  if(L>=80)throw Error("raise tested primes");
  for(const g of A){
   const y=Z+g,N=P.map((p,j)=>M[j]|(1n<<BigInt((2*y)%p)));
   if(N.every((m,i)=>m!==full[i])){t.push(g);rec(L+1,y,N,t);t.pop();}
  }
 }
 rec(0,0,bit,[]);
 if(sample?.length!==counts.length-1)throw Error("witness");
 return {A,counts,short:2*short,sample};
}
function actual(N,A){
 const b=N+1000, C=new Uint8Array(b+1); C[0]=C[1]=1;
 for(let p=2;p*p<=b;p++)if(!C[p])for(let v=p*p;v<=b;v+=p)C[v]=1;
 let prev=3,m=0,begin=3,best=0,end=0,hits=[],loBest=0;
 for(let q=5;q<=b;q+=2)if(!C[q]){
  if(A.includes((q-prev)/2)){if(!m)begin=prev;m++;if(begin<=N){if(m>best){best=m;hits=[];}if(m===best)hits.push([begin,q]);}if(begin<=83)loBest=Math.max(loBest,m);}
  else m=0;prev=q;
 }
 return {N,A,best,hits,loBest};
}
return actual(50000000,[1,3,5,7]);
})();
if(full.best!==14||String(full.hits)!=="4201,4289")throw Error("four-gap scan");
```
