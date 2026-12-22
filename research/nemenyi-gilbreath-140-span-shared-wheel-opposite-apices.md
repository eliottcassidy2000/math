# Shared wheel phases for opposite Gilbreath apices at span 140

Start from the eight sharp templates and geometric phase census in [the second actual vertex note](https://github.com/eliottcassidy2000/math/blob/9627fa4ac36d2a365981adfe745560242e8465b4/research/erdos-gilbreath-140-span-second-actual-vertex-phase-apex-spectrum.md). Keep the template and mask as labels, including for duplicate offset lists. Compute each apex by taking consecutive half-gaps and iterating absolute differences to a single value. All statements below concern this finite family, not the original leading column.

## The extra common-wheel test

For two 10-point tapes A,B define U=A∪B. If both starts share a residue modulo a prime p, larger than p, their common residue must avoid −U modulo p. The number of choices is p−|U mod p|. For U of size at most 20 no prime greater than 19 can veto all choices. Thus a pair has common phases through arbitrarily many finite prime powers if and only if U passes at p=2,3,5,7,11,13,17,19. Higher powers of these primes add no veto: every permissible residue mod p lifts freely.

Out of 4,444 opposite-apex pairs that share some mod-77 phase, 1,576 pass the common-wheel test. All 2,868 losses are vetoed at 5; 324 of them are vetoed also at 13. In contrast, **all 826 same-template pairs that share a mod-77 phase pass**. All 50 phases in the earlier census still have an opposite-apex pair after the test, and 48 have a pair entirely inside one template.

| Apices | Mod 77 compatible | All primes compatible | Both within one template |
|---|---:|---:|---:|
|0,2|2766|980|528|
|0,4|990|352|170|
|0,6|252|76|36|
|2,4|310|120|68|
|2,6|94|32|20|
|4,6|32|16|4|

A one-slot example is template 2, masks 8 and 24 (both zero-based): A=(0,14,18,48,56,60,98,108,138,140), B=(0,14,18,50,56,60,98,108,138,140). The apices are 0 and 6. The unique common residue mod 2310 is 383 (phase 75 mod 77).

## Conditional simultaneous realization at fixed separation

Suppose A,B pass the common-wheel test and r mod M avoids −U at each prime dividing M. Choose once and for all L>140 divisible by M and by every prime ≤19. The 20 offsets W=A∪(L+B) have exactly the union's residues at primes ≤19, and no larger prime can be covered. To prescribe consecutive primes in both windows, assign a distinct fresh prime q> L+140, coprime to M, to each unselected offset j in [0,140]∪[L,L+140]. Impose x≡−j mod q and x≡r mod M by CRT. Each q misses every selected offset because all these offsets differ by less than q. Write x=x₀+Dt for the resulting progression modulo D. The 20 linear forms x₀+w+Dt for w∈W are admissible: at primes dividing D their constants are units, and at every other prime multiplication by D is invertible and W is admissible. Dickson's prime-tuples conjecture would give infinitely many t with all 20 forms prime. For large t every unselected position has its assigned proper divisor. The starts x and x+L therefore have *the same prescribed phase*, fixed separation L, and their two exact apices. This proves a conditional actual-prime ambiguity for arbitrarily strong finite wheel reads, not an actual nonzero vertex or a proof of Gilbreath.

## Reproduction (JavaScript)
```js
const T=[[[122,128],[18,38],[60,68],[134,138],[48,50],[0,14,42,98,140]],[[122,128],[18,38],[48,60],[90,92],[134,138],[0,14,42,98,140]],[[108,128],[18,38],[60,68],[134,138],[48,50],[0,14,56,98,140]],[[102,122],[12,32],[54,72],[2,6],[90,92],[0,42,84,126,140]],[[18,38],[108,128],[68,86],[134,138],[48,50],[0,14,56,98,140]],[[12,18],[102,122],[80,92],[48,50],[2,6],[0,42,98,126,140]],[[12,18],[102,122],[72,80],[2,6],[90,92],[0,42,98,126,140]],[[12,32],[102,122],[72,80],[2,6],[90,92],[0,42,84,126,140]]];
const primes=[2,3,5,7,11,13,17,19], V=[];
for (let t=0;t<T.length;t++) for (let m=0;m<32;m++) {
  const o=[...T[t][5],...T[t].slice(0,5).map((v,j)=>v[m>>j&1])].sort((a,b)=>a-b);
  let g=o.slice(1).map((v,j)=>(v-o[j])/2);
  while(g.length>1)g=g.slice(1).map((v,j)=>Math.abs(v-g[j]));
  V.push({t,m,o,a:g[0]});
}
const table={}, lost={}, allPhase=new Set, samePhase=new Set;
for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){
  const A=V[i],B=V[j];if(A.a===B.a)continue;
  const U=[...new Set([...A.o,...B.o])],k=[A.a,B.a].sort((a,b)=>a-b).join(',');
  const bad=primes.filter(p=>new Set(U.map(x=>x%p)).size===p);
  if(bad.includes(7)||bad.includes(11))continue;
  const row=table[k]??=[0,0,0]; row[0]++;
  if(bad.length){lost[bad]=(lost[bad]??0)+1;continue;}
  row[1]++;if(A.t===B.t)row[2]++;
  for(let r=0;r<77;r++)if(U.every(x=>(r+x)%7&&(r+x)%11)){
      allPhase.add(r);if(A.t===B.t)samePhase.add(r);
  }
}
console.log(table,lost,allPhase.size,samePhase.size);
```

## Archive transfers
- [Golay centroid torsion and marked pants seam](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/golay23_89_torsion_pants_minimal_gluing_erdos_20261212.md): The projected centroid is not enough to compose a gluing; here a shared mod-77 mark does not determine whether two CRT lanes can use the same phase.
- [The +100 quartet and the 1009 repunit handoff](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/prime_quartet_27_41_marked_1009_repunit_20261208.md): Keep the prime columns separate before gluing, distinguishing the two constituents of a veto at 5 and 13 from a single pooled count.
- [Golay 89/−11 alias census](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/ramanujan_binary_golay_89_cell_associativity_six_mark_torsion_20261212.md): Record which marked lifts are removed, not just the fact that every pooled phase still has at least one surviving lift.
