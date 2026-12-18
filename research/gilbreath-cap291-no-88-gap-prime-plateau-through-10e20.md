# Cap-291 actual upper bound 87 through 10^20

The [full-wheel cutoff 96](https://github.com/eliottcassidy2000/math/blob/cf0efc0b43d95fc8e8c164f6c3f8d1b3b03ab14b/research/gilbreath-cap291-all-wheel-96-and-finite-prime-exclusion.md) and [six-word exclusion through 10^23](https://github.com/eliottcassidy2000/math/blob/8ebee4c2a7c07ed0b19b578653a4ef9a63b755de/research/gilbreath-cap291-extremal-prime-exclusion-10e23.md) only remove the very longest words. Instead keep all viable 88-gap words, including ones which are not substrings of a longest word. These have two possible height pairs, (15,159) and (15,162). There are **88 and 14** distinct words respectively, with orientation retained. Of **5,499,933** starting residues above 1009 left by the greedily chosen CRT sub-banks, none survives the remaining primes through 1009. A direct check at smaller odd primes is also empty. Thus no true high alternating plateau at half-gap cap ≤291 starting at an odd prime ≤10^20 has 88 or more half-gaps. This improves the *length* bound on the shorter height interval, not the 10^23 result on length 96. Neither says whether 87 is attainable.

For reference, the nearby word counts and actual test margins are:
```
gaps | (15,159) | (15,162) | starts after CRT | survivors through 1009
 90  |    58    |     0    |    1,149,643     | 0
 89  |    68    |     6    |    2,158,208     | 0
 88  |    88    |    14    |    5,499,933     | 0
```
No other height pair has an all-wheel word of length ≥84 by the full earlier census. The two height pairs share the small difference 15 but do not share admissible words. This is the marked lesson from the [unknown subset tags](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-prime-tags-and-all-subset-obstruction.md): checking only near the brightest witness misses whole address fibers. The [hidden mixed direction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) suggests retaining the physical start in every mask and not permuting endpoint order when changing tests. And the [cap-291 full CRT read](https://github.com/eliottcassidy2000/abstract-structures/blob/c58a28cd99c3518a9f97bf2eae11c267727c163d/abstract-concepts/gilbreath-291-all-wheel-and-bounded-CRT-sieve.md) supplies monotone least-start pruning.

## Exact replay

Use wheel from the full-wheel note. Setting both its minimum and ceiling to N returns every length-N word in stats.words, with all initial marks pooled but physical word labels preserved. Primes above N+1 cannot rule out a word, so the old bank through 103 suffices for this step. Sieve actual candidate starts with all primes through 1009 using exact BigInt. As soon as the CRT modulus exceeds the height bound, only its smallest nonnegative residue can represent a bounded start. Branches with larger current residue are safely discarded, since the next representative is always r+Wk for a nonnegative k.

```js
const testWords = function testWords(words,B,primeCap=509){
 const ps=[];for(let p=2;p<=primeCap;p++)if(ps.every(q=>p%q))ps.push(p);
 let count=0,surv=[],maxW=0n, profile=[];
 for(const raw of words){
  const O=[0];for(const g of raw.split(",").map(Number))O.push(O.at(-1)+6*g);
  const rows=ps.map(p=>[p,Array.from({length:p},(_,r)=>r).filter(r=>O.every(x=>(r+x)%p))]);if(rows.some(([,S])=>!S.length))continue;
  const sorted=rows.slice().sort((a,b)=>a[1].length*b[0]-b[1].length*a[0]);
  let W=1n,chosen=new Set,st=[];
  for(const [p,S] of sorted){
   const q=BigInt(p),iv=Array.from({length:p},(_,i)=>i).find(i=>W*BigInt(i)%q===1n);chosen.add(p);
   st.push([q,W,Array.from({length:p},(_,r)=>S.map(t=>((t-r)*iv%p+p)%p).sort((a,b)=>a-b))]);W*=q;if(W>B)break;
  }
  if(W<=B)throw Error("modulus");if(W>maxW)maxW=W;
  const tests=rows.filter(([p])=>!chosen.has(p)).map(([p,S])=>[BigInt(p),new Set(S)]);
  let local=0;
  function dfs(i,r){if(i===st.length){if(r<=BigInt(primeCap))return;local++;if(tests.every(([p,S])=>S.has(Number(r%p))))surv.push({start:String(r),raw});return;}
   const [q,w,tab]=st[i];for(const k of tab[Number(r%q)]){const z=r+w*BigInt(k);if(z>B)break;dfs(i+1,z);}
  }
  dfs(0,0n);count+=local;profile.push(local);
 }
 return {count,surv,maxW:String(maxW),profile};
};
const P=[5,7,11,13,17], E=[19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103];
for(const [N,l,r,K] of [[90,58,0,1149643],[89,68,6,2158208],[88,88,14,5499933]]){
 const A=wheel(48,5,96,P,E,N,N).stats?.words??[];
 const B=wheel(49,5,97,P,E,N,N).stats?.words??[];
 const z=testWords([...A,...B],10n**20n,1009);
 if(A.length!==l||B.length!==r||z.count!==K||z.surv.length)throw Error('bounded height scan '+N);
}
const C=new Uint8Array(30001);
for(let p=2;p*p<C.length;p++)if(!C[p])for(let k=p*p;k<C.length;k+=p)C[k]=1;
const odd=[];for(let p=3;p<C.length;p+=2)if(!C[p])odd.push(p);
for(let k=0;odd[k]<=1009;k++){
 const G=Array.from({length:88},(_,j)=>(odd[k+j+1]-odd[k+j])/2);
 const h=Math.max(...G),D=G.slice(1).map((g,j)=>Math.abs(g-G[j]));
 if(h<=291&&D.every((d,j)=>d===D[j%2])&&2*Math.abs(D[1]-D[0])>=h)throw Error('small prime survivor');
}
```
