# Extremal admissible prime runs are automatically self-guarded

In the [finite reduction for capped-gap runs](https://github.com/eliottcassidy2000/math/blob/d5ac2404a39bad95223baffb66ce919d489da525/research/gilbreath-bounded-prime-runs-exact-finite-reduction-to-admissibility.md), a largest admissible template made prime would realize the actual maximum. No extra congruences for composite gaps are needed on an *extremal* template. Here is the precise reason, and the sharp guarded prefixes for caps eight and ten.

**Lemma.** Let \(G\) be a positive integer gap cap and \(H\subset[0,W]\) an admissible template with endpoints 0 and \(W\), all its gaps at most \(G\), and its cardinality \(k\) maximum among all such admissible templates. For every omitted \(j\in[-G,W+G]\), some prime \(p\le k+1\) has exactly one missing residue for \(H\), namely \(j\bmod p\). Consequently, if all translates \(s+h\) with \(h\in H\) are prime and exceed \(k+1+G\), then all translated holes in this entire window are composite (for large positive \(s\)). The primes at \(s+H\) are consecutive and form a *maximal* \(G\)-capped run.

Indeed inserting \(j\) preserves the gap cap and would increase \(k\), so \(H\cup\{j\}\) is not admissible. A filled prime clock has length at most \(k+1\); because adding just \(j\) completes it, that is its only missing residue. The simultaneous primes force \(s\equiv-j\bmod p\), so the hole is composite. This is a monotone one-site certificate; the proof works for any extension-closed rule on offset sets where insertion at the proposed position is ruled out by extremal size. More locally, for any admissible bank and any hole \(j\), if no tested prime has \(j\) as the sole missing class then each prime has at least one choice preserving both the bank and \(j\). CRT glues those choices, proving that no *universal* guard of that hole follows from the tested prime prefix alone.

## Exact guards for the six plus six maximal templates

Use the [six cap-eight templates](https://github.com/eliottcassidy2000/math/blob/895ba0cf7955d91e13cfff5edd2a602f886d9796/research/gilbreath-gap-eight-six-extremizers-and-sharp-wheel-spacing.md) and the [six cap-ten templates](https://github.com/eliottcassidy2000/math/blob/8af715fc84b770d9d6c381744ec6458fc7ee5b87/research/gilbreath-gap-ten-seventy-five-and-three-deletions.md). For every cap-eight extremizer, the least prime prefix forcing *both* exterior shoulders ends at **7**, while the least prefix forcing all holes inside ends at **19**. For cap ten the shoulders need **19 and 23** in one order or the reflected order, while the interior needs **37**. By contrast, the exact marked start addresses use primes up to 23 and 41 respectively. So the position mark, internal compositeness, and stopping shoulders cost different cuts.

The least-guard-prime histograms, counting both shoulders and the interior, coincide across the six templates at each cap:
\[
\begin{array}{c|rrrrrrrrrrrr}
p&2&3&5&7&11&13&17&19&23&29&31&37\\
G=8&102&35&14&8&3&1&0&1&0&0&0&0\\
G=10&235&79&31&18&9&6&5&5&4&2&1&1.
\end{array}
\]
Only primes with a singleton missing class enter these histograms. Thus each pair, triple, or quadruple admissible union of well separated maximal templates would yield actual maximal consecutive runs directly under Dickson, without an extra progression for the omissions. This states a conditional realization, not an actual prime occurrence.

~~~js
const V=[[[0,2,6,8,12,20,26,30,32,36,42,48,50,56,60,68,72,78,86,90,92,98,102,110,116,120,126,132,138,140,146,152,156,158,162,168,170,176,182,186,188],[0,2,6,8,12,20,26,30,32,36,42,48,50,56,60,68,72,78,86,92,98,102,110,116,120,126,132,138,140,146,152,156,158,162,168,170,176,180,182,186,188],[0,2,6,12,20,26,30,32,36,42,48,50,56,60,68,72,78,86,90,92,98,102,110,116,120,126,132,138,140,146,152,156,158,162,168,170,176,180,182,186,188],[0,2,6,8,12,18,20,26,30,32,36,42,48,50,56,62,68,72,78,86,90,96,98,102,110,116,120,128,132,138,140,146,152,156,158,162,168,176,182,186,188],[0,2,6,8,12,18,20,26,30,32,36,42,48,50,56,62,68,72,78,86,90,96,102,110,116,120,128,132,138,140,146,152,156,158,162,168,176,180,182,186,188],[0,2,6,12,18,20,26,30,32,36,42,48,50,56,62,68,72,78,86,90,96,98,102,110,116,120,128,132,138,140,146,152,156,158,162,168,176,180,182,186,188]],[[0,2,6,12,14,20,24,26,30,32,42,44,54,62,72,80,86,96,102,110,116,122,132,140,144,146,150,156,164,174,182,186,194,200,206,210,212,216,224,234,242,252,254,264,266,270,272,276,284,290,296,306,312,320,326,336,342,350,354,356,366,374,380,384,392,402,410,416,420,422,426,432,440,444,450],[0,2,6,12,14,20,24,26,30,32,42,44,54,62,72,80,86,96,102,110,116,122,132,140,144,146,150,156,164,174,182,186,194,200,206,210,212,216,224,234,240,242,252,254,264,266,270,272,276,284,290,296,306,312,320,326,336,342,350,354,356,366,374,380,384,392,402,410,416,420,422,432,440,444,450],[0,2,6,12,14,20,24,26,30,32,42,44,54,62,72,80,86,96,102,110,116,122,132,140,144,146,150,156,164,174,182,186,194,200,206,210,216,224,234,240,242,252,254,264,266,270,272,276,284,290,296,306,312,320,326,336,342,350,354,356,366,374,380,384,392,402,410,416,420,422,426,432,440,444,450],[0,6,10,18,24,28,30,34,40,48,58,66,70,76,84,94,96,100,108,114,124,130,138,144,154,160,166,174,178,180,184,186,196,198,208,210,216,226,234,240,244,250,256,264,268,276,286,294,300,304,306,310,318,328,334,340,348,354,364,370,378,388,396,406,408,418,420,424,426,430,436,438,444,448,450],[0,6,10,18,28,30,34,40,48,58,66,70,76,84,94,96,100,108,114,124,130,138,144,154,160,166,174,178,180,184,186,196,198,208,210,216,226,234,238,240,244,250,256,264,268,276,286,294,300,304,306,310,318,328,334,340,348,354,364,370,378,388,396,406,408,418,420,424,426,430,436,438,444,448,450],[0,6,10,18,24,28,30,34,40,48,58,66,70,76,84,94,96,100,108,114,124,130,138,144,154,160,166,174,178,180,184,186,196,198,208,216,226,234,238,240,244,250,256,264,268,276,286,294,300,304,306,310,318,328,334,340,348,354,364,370,378,388,396,406,408,418,420,424,426,430,436,438,444,448,450]]];

function ledger(v,G){
 const P=Array.from({length:v.length},(_,i)=>i+2).filter(p=>{
  for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;
 });
 const S=P.flatMap(p=>{
  const R=new Set(v.map(x=>x%p));
  if(R.size!==p-1)return [];
  let j=0;while(R.has(j))j++;return [[p,j]];
 });
 const W=v.at(-1),m=[0,0,0],hist={};
 for(let j=-G;j<=W+G;j++)if(!v.includes(j)){
   const t=S.find(([p,r])=>((j%p)+p)%p===r);
   if(!t)throw Error('unguarded slot '+j);
   const p=t[0],i=j<0?0:j>W?2:1;
   m[i]=Math.max(m[i],p);hist[p]=(hist[p]??0)+1;
 }
 return [m,hist];
}
for(const v of V[0]){
 const [m,h]=ledger(v,8);
 if(m.join()!=='7,19,7'||JSON.stringify(h)!=='{"2":102,"3":35,"5":14,"7":8,"11":3,"13":1,"19":1}')throw Error('cap eight');
}
for(const v of V[1]){
 const [m,h]=ledger(v,10);
 if(!['19,37,23','23,37,19'].includes(m.join())||JSON.stringify(h)!=='{"2":235,"3":79,"5":31,"7":18,"11":9,"13":6,"17":5,"19":5,"23":4,"29":2,"31":1,"37":1}')throw Error('cap ten');
}
~~~
